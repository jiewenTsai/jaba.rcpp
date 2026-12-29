# Lagrange 乘數檢定：模型多一項要不要，只用沒有那一項的擬合（虛無模型）。
#   s   新參數的分數，在虛無模型的解、新參數等於虛無值的地方
#   I   全部參數的資訊：預設是期望資訊（從虛無模型模擬，見 expected_information()），也可以用觀察資訊
#   W   I_dd - I_dn I_nn^{-1} I_nd：舊參數也要估，扣掉之後剩下的資訊
#   LM = s' W^{-1} s，卡方，自由度是新參數的個數
# 舊參數完全吸收的方向（例如每題都平移、而潛在變數的平均也自由）沒有資訊，不算自由度。

#' Test a term or a larger model from the fit of the smaller one
#'
#' The Lagrange multiplier test (also called score test, or modification index)
#' asks if a term is needed that the fitted model does not have. Only the
#' fitted model is used; the larger model is built but not fitted.
#'
#' **A term.** `add = y ~ delta[item] * z[person]` adds the term on the right to
#' the first argument of the distribution of the observed variable `y`, which is
#' the logit of a `bernoulli(logit = )` and the mean of a `normal()`. Names that
#' are neither in the model nor in its data are new parameters. Write them with
#' their index (`delta[item]`), or without one for a single value (`delta`).
#' The hypothesis is that all of them are 0, so the term must be 0 when they are 0.
#' Data that the model does not have goes in `data`. Some uses:
#'
#' * `y ~ delta[item] * z[person]`: a shift of the difficulty of each item along
#'   `z` (uniform differential item functioning). For `z` that is related to the
#'   latent variable, put `z` in its mean first; see the section on impact in
#'   [cond_score_test()].
#' * `y ~ delta[item] * z[person] * theta[person]`: a change of the
#'   discrimination.
#' * `lt ~ delta[item] * y`: the test of conditional independence between
#'   responses and response times of van der Linden and Glas (2010). A positive
#'   `delta` means that correct responses take longer. When a response or a time is
#'   missing, the rows of `y` and `lt` are different cells. For the index names of
#'   [cond_data()] (`person`, `item` and `person_t`, `item_t`) every time is then
#'   paired with the response of the same person and item, with a message, and the
#'   term is 0 for a time without a response. For other names the test stops.
#'
#' A covariate of the persons, `z[person]`, needs one value for each person of the
#' model, in the order of the model. With names, it is put in the order of the
#' labels. [cond_data()] leaves out persons without any data.
#'
#' **A model.** `model` is the larger model, written in full. `null` gives the
#' values of its new parameters at which it is the same as the fitted model, for
#' example `null = c(delta = 0)`, or `null = c(a = 1)` for the slopes of a 2PL
#' against a Rasch model. They must lie inside the allowed range; a variance at 0
#' cannot be tested in this way.
#'
#' **The statistic** needs the information of all parameters at the null values.
#' `information = "expected"` takes the expected information under the fitted model,
#' computed from the scores of simulated persons (at least 5000, with a fixed seed,
#' so the result is always the same; the simulation error of the statistic is about
#' 2 percent). It is always positive definite, keeps the size of the test, and
#' is close to the likelihood ratio statistic. `"observed"` uses the second
#' derivatives at the null values for the observed data. It needs no simulation, but
#' with a few hundred persons it rejects too often (0.10 instead of 0.05 in a
#' simulation with 200 persons, where `"expected"` had 0.04 and the likelihood ratio test
#' 0.03), and it can fail when the larger model is far away. Use `"observed"` when a covariate in
#' `data` was computed from the responses or times themselves, because the simulation
#' keeps the covariates as they are. Without an integrated
#' variable the observed information is always used. The function checks that the larger model has
#' the log-likelihood of the fit at the null values. Before you act on a result, fit
#' the larger model and compare the two with [anova()][anova.jaba_cond_ecm]. A direction in which the old
#' parameters do the same job as the new ones carries no information; it is left
#' out, and `df` is smaller. An element without information (for example an item
#' for which the covariate is always 0) has an empty row.
#'
#' A parameter of the fit whose estimate lies on a bend of the model (`pmin(a, 1)` with `a` at 1) has no
#' score there. The test takes it as known, with a warning. When the null value of a new parameter lies on a
#' bend (`pmax(delta, 0) * z[person]`) the function stops.
#'
#' With several new parameters the first row tests all of them. The other rows
#' test one element each, as if only this element were added; new parameters with
#' the same index are tested together. `estimate` is the value after one
#' Newton step.
#'
#' @param fit A fit from [cond_ecm()] with `prior = "ml"`: the smaller model.
#' @param add A formula, see above.
#' @param data A named list with data that the model does not have yet.
#' @param model The larger model, from [jaba.graph::jaba_model()]. Not together with
#'   `add`.
#' @param null For `model`: the values of its new parameters under the null
#'   hypothesis, by name.
#' @param information `"expected"` or `"observed"`, see above.
#' @return A data frame of class `jaba_cond_test` with `test`, `statistic`,
#'   `df`, `p.value`, `p.holm` (Holm, over the elements) and `estimate`. The
#'   attributes `score` and `information` hold the score of the new parameters and
#'   their information, `information_type` says which one it is.
#' @references
#' Falk, C. F., and Monroe, S. (2018). On Lagrange multiplier tests in
#' multidimensional item response theory: Information matrices and model
#' misspecification. *Educational and Psychological Measurement*, 78(4),
#' 653-678. \doi{10.1177/0013164417714506}
#'
#' Glas, C. A. W. (1999). Modification indices for the 2-PL and the nominal
#' response model. *Psychometrika*, 64(3), 273-294. \doi{10.1007/BF02294296}
#'
#' van der Linden, W. J., and Glas, C. A. W. (2010). Statistical tests of
#' conditional independence between responses and/or response times on test
#' items. *Psychometrika*, 75(1), 120-139. \doi{10.1007/s11336-009-9129-9}
#' @seealso [anova()][anova.jaba_cond_ecm] when both models are fitted.
#' @examples
#' set.seed(1)
#' N <- 300
#' person <- rep(seq_len(N), 5)
#' item <- rep(1:5, each = N)
#' z <- rbinom(N, 1, 0.5)
#' eta <- rnorm(N)[person] - c(-1, -0.5, 0, 0.5, 1)[item]
#' y <- rbinom(N * 5, 1, plogis(eta + (item == 2) * z[person]))
#' model <- jaba.graph::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(model, list(y = y, person = person, item = item, N = N, J = 5))
#' fit <- cond_ecm(cm, prior = "ml")
#' cond_lm_test(fit, add = y ~ delta[item] * z[person], data = list(z = z))
#' @export
cond_lm_test <- function(fit, add = NULL, data = NULL, model = NULL, null = NULL, information = c("expected", "observed")) {
  information <- match.arg(information)
  need_ml(fit, "cond_lm_test()", held = TRUE)
  if (is.null(add) == is.null(model)) {
    stop("jaba: give either the term to test, add = y ~ delta[item] * z[person], or a larger model, model = m1 and null = c(delta = 0)",
      call. = FALSE)
  }
  data <- check_new_data(fit$cm, data)
  if (is.null(add)) {
    alt <- larger_model(fit, model, null, data)
  } else {
    if (!is.null(null)) stop("jaba: `null` goes with `model`. The parameters of `add` are tested at 0", call. = FALSE)
    alt <- added_term(fit, add, data)
  }
  lm_statistics(alternative_fit(fit, alt), alt, information)
}

observed_vars <- function(cm) {
  unique(vapply(cm$ir$decls[user_data_decls(cm)], `[[`, character(1), "target"))
}

check_new_data <- function(cm, data) {
  if (is.null(data)) return(list())
  data <- as.list(data)
  if (is.null(names(data)) || any(!nzchar(names(data)))) {
    stop("jaba: `data` must be a named list, for example data = list(z = z)", call. = FALSE)
  }
  clash <- intersect(names(data), c(names(cm$source$data), names(cm$values), all.names(cm$source$model$expr)))
  if (length(clash) > 0) stop(sprintf("jaba: `%s` in `data` is already a name in the model. Use another name", clash[1]), call. = FALSE)
  for (v in names(data)) {
    if (anyNA(data[[v]])) stop(sprintf("jaba: `%s` in `data` has missing values", v), call. = FALSE)
  }
  data
}

# add = y ~ 項：找出新參數與它們的維度，加進 y 的宣告
added_term <- function(fit, add, data) {
  cm <- fit$cm
  if (!inherits(add, "formula") || length(add) != 3 || !is.name(add[[2]])) {
    stop("jaba: `add` must be a formula with an observed variable on the left, for example add = y ~ delta[item] * z[person]", call. = FALSE)
  }
  y <- as.character(add[[2]])
  term <- shown <- add[[3]]
  targets <- observed_vars(cm)
  if (!y %in% targets) {
    stop(sprintf("jaba: `%s` is not an observed variable of the model.%s The observed variables: %s", y, did_you_mean(y, targets),
      paste(targets, collapse = ", ")), call. = FALSE)
  }
  paired <- pair_rows(cm, y, term, align_data(cm, term, data))
  term <- paired$term
  data <- paired$data
  all_data <- c(cm$source$data, data)
  known <- c(names(all_data), names(cm$values), "pi")
  new <- list()
  walk <- function(e) {
    if (is.name(e) && nzchar(as.character(e)) && !as.character(e) %in% known) new[[as.character(e)]] <<- new[[as.character(e)]] %||% character()
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && !as.character(e[[2]]) %in% known) {
      v <- as.character(e[[2]])
      index <- as.list(e)[-(1:2)]
      if (!all(vapply(index, is.name, TRUE))) stop(sprintf("jaba: write the new parameter `%s` with the names of indexes, for example %s[item]", v, v), call. = FALSE)
      index <- vapply(index, as.character, "")
      lost <- setdiff(index, names(all_data))
      if (length(lost) > 0) {
        have <- index_names(cm)
        stop(sprintf("jaba: the index `%s` of `%s` is not in the data.%s The indexes of this model: %s", lost[1], v,
          did_you_mean(lost[1], have), paste(have, collapse = ", ")), call. = FALSE)
      }
      if (!is.null(new[[v]]) && !identical(new[[v]], index)) stop(sprintf("jaba: the new parameter `%s` is written with two different indexes", v), call. = FALSE)
      new[[v]] <<- index
      return(invisible())
    }
    if (identical(e[[1]], as.name("%*%"))) {
      lost <- setdiff(all.vars(e), known)
      if (length(lost) > 0) {
        stop(sprintf("jaba: the length of `%s` is not known in a matrix product. Write the larger model in full: cond_lm_test(fit, model = m1, null = c(%s = 0))",
          lost[1], lost[1]), call. = FALSE)
      }
    }
    for (a in as.list(e)[-1]) walk(a)
  }
  walk(term)
  if (length(new) == 0) {
    stop(sprintf("jaba: the term %s has no new parameter: all its names are already in the model. Write one, for example delta[item] * z[person]",
      deparse1(term)), call. = FALSE)
  }
  check_products(term, names(new), known)
  declare <- function(v) {
    n <- vapply(new[[v]], \(i) index_size(cm, i, all_data[[i]]), integer(1), USE.NAMES = FALSE)
    if (length(n) == 0) return(bquote(.(as.name(v)) ~ normal(0, 1)))
    bquote(.(as.name(v)) ~ normal(0, 1, dim = .(if (length(n) == 1) n else as.call(c(as.name("c"), as.list(n))))))
  }
  model <- add_term(cm$source$model, y, term, before = lapply(names(new), declare))
  same <- length(unique(new)) == 1 && length(new[[1]]) == 1
  list(cm = suppressMessages(rebuild_model(cm, data, model, values = fit$values)), new = names(new), null = lapply(new, \(x) 0),
    by = if (same) new[[1]], title = sprintf("Lagrange multiplier test of %s in `%s`", deparse1(shown), y))
}

# 兩個新參數相乘：在 0 的地方兩個的分數都是 0，什麼都檢定不了。多半是忘了給資料
check_products <- function(term, new, known) {
  strip <- function(e) {
    if (is.call(e) && identical(e[[1]], as.name("["))) return(e[[2]])
    if (is.call(e)) for (k in seq_along(e)[-1]) e[[k]] <- strip(e[[k]])
    e
  }
  term <- strip(term)
  for (v in new) {
    slope <- tryCatch(stats::D(term, v), error = function(e) NULL)
    both <- intersect(all.vars(slope), setdiff(new, v))
    if (length(both) > 0) {
      stop(sprintf(paste0("jaba: `%s` and `%s` are both new names and multiply each other, so the term cannot be tested at 0. ",
        "If one of them is data, give it: data = list(%s = %s)"), v, both[1], both[1], both[1]), call. = FALSE)
    }
  }
}

# 索引有幾個值：模型裡用同一個索引的參數有幾個，就是幾個
index_size <- function(cm, name, x) {
  axes <- index_axes(cm, name)
  if (length(axes) > 0) {
    v <- cm$values[[names(axes)[1]]]
    return(as.integer((dim(v) %||% length(v))[axes[[1]]]))
  }
  if (is.factor(x)) return(nlevels(x))
  if (is.character(x)) return(length(unique(x)))
  as.integer(max(x))
}

# model = m1：新參數的虛無值要全部給
larger_model <- function(fit, model, null, data) {
  if (!inherits(model, "jaba_dsl")) stop("jaba: `model` must come from jaba.graph::jaba_model()", call. = FALSE)
  cm <- suppressMessages(rebuild_model(fit$cm, align_data(fit$cm, model$expr, data), model, values = fit$values))
  check_pairs(cm, fit$cm)
  new <- setdiff(cm$est_vars, fit$cm$est_vars)
  lost <- setdiff(fit$cm$est_vars, cm$est_vars)
  if (length(lost) > 0) {
    stop(sprintf("jaba: `model` has no `%s`, which the fitted model has. The larger model must contain the fitted one with the same names",
      lost[1]), call. = FALSE)
  }
  if (length(new) == 0) stop("jaba: `model` has no parameter that the fitted model does not have, so there is nothing to test", call. = FALSE)
  for (v in setdiff(cm$est_vars, new)) {
    if (length(cm$values[[v]]) != length(fit$values[[v]])) {
      stop(sprintf("jaba: `%s` has %d elements in `model` and %d in the fit", v, length(cm$values[[v]]), length(fit$values[[v]])), call. = FALSE)
    }
  }
  null <- as.list(null)
  odd <- setdiff(names(null), new)
  if (length(odd) > 0) {
    stop(sprintf("jaba: `null` names `%s`, which is not a new parameter of `model`. The new ones: %s", odd[1], paste(new, collapse = ", ")),
      call. = FALSE)
  }
  open <- setdiff(new, names(null))
  if (length(open) > 0) {
    stop(sprintf("jaba: give the value of `%s` at which `model` is the fitted model, for example null = c(%s = 0)", open[1], open[1]),
      call. = FALSE)
  }
  for (v in new) {
    if (!is.numeric(null[[v]]) || !length(null[[v]]) %in% c(1, length(cm$values[[v]])) || !all(is.finite(null[[v]]))) {
      stop(sprintf("jaba: `null$%s` must be one number or %d numbers", v, length(cm$values[[v]])), call. = FALSE)
    }
  }
  list(cm = cm, new = new, null = null[new], by = NULL,
    title = sprintf("Lagrange multiplier test of %s in the larger model", paste(sprintf("%s = %s", new,
      vapply(null[new], \(x) paste(format(unique(x)), collapse = ", "), "")), collapse = ", ")))
}

# 大模型在虛無模型的解上，當成一個擬合（給 fit_frame()）。節點數與放法跟著原來的擬合
alternative_fit <- function(fit, alt) {
  cm <- alt$cm
  values <- cm$values
  for (v in alt$new) values[[v]][] <- alt$null[[v]]
  values <- enforce_fixed(cm, values)
  plan <- ald_blocks_numeric(cond_plan(cm), cm)
  # 使用者給的搜尋範圍（bounds = ）
  for (v in intersect(names(plan), names(fit$plan))) if (!is.null(plan[[v]]$support)) plan[[v]]$support <- fit$plan[[v]]$support
  setup <- keep_seed(ecm_setup(cm, plan, "ml", fit$n_nodes, fit$adaptive))
  setup$adaptive <- isTRUE(fit$adaptive)
  setup$unit <- param_units(cm, plan, values)
  setup <- place_nodes(cm, setup, values)
  value <- ecm_objective(cm, setup, values)$value
  at_fit <- utils::tail(fit$objective, 1)
  if (!isTRUE(abs(value - at_fit) <= 1e-6 * (1 + abs(at_fit)))) {
    stop(sprintf(paste0("jaba: at the null values the larger model has the log-likelihood %.4f, and the fit has %.4f. ",
      "It must be the fitted model there: a term must be 0 when its new parameters are 0"), value, at_fit), call. = FALSE)
  }
  structure(list(cm = cm, plan = plan, setup = setup, values = values, prior = "ml", converged = TRUE), class = "jaba_cond_ecm")
}

# 期望資訊：在虛無值上抽新的人與新的資料，單位的分數外積的平均。設計（哪些格子、共變數）不變。
# 人數至少 5000，參數多的時候更多，外積的反矩陣才準。種子固定，使用者的亂數不動
expected_information <- function(fr, size, n_least = 5000) {
  cm <- fr$cm
  v0 <- fr$v0
  observed <- observed_targets(cm)
  keep <- setdiff(cm$est_vars, unlist(cm$latent, use.names = FALSE))
  units <- length(fr$unit_loglik(v0))
  n_rep <- ceiling(max(n_least, 50 * fr$p) / units)
  keep_seed({
    set.seed(1)
    I <- 0
    for (b in seq_len(n_rep)) {
      drawn <- simulate_values(cm, fr$values, keep)
      setup <- place_nodes(cm, fr$setup, drawn)
      S <- unit_scores(\(v) {
        x <- fr$at(v)
        x[observed] <- drawn[observed]
        unit_loglik_at(cm, setup, x)
      }, v0, size)
      I <- I + crossprod(S)
    }
    I / n_rep
  })
}

lm_statistics <- function(whole, alt, information) {
  cm <- alt$cm
  fr <- fit_frame(whole)
  # 新參數的元素：名稱、在 v 裡的位置
  elements <- do.call(rbind, lapply(alt$new, \(v) {
    n <- length(cm$values[[v]])
    if (length(fr$index[[v]]) != n) {
      stop(sprintf("jaba: `%s` is a covariance matrix or a probability vector, which cond_lm_test() does not test. Fit the larger model and use anova()",
        v), call. = FALSE)
    }
    data.frame(var = v, k = seq_len(n), name = elem_names(v, n, cm), at = fr$index[[v]],
      fixed = seq_len(n) %in% which(is.finite(cm$fixed[[v]] %||% rep(NA_real_, n))))
  }))
  edge <- which(is.na(elements$at) & !elements$fixed)
  if (length(edge) > 0) {
    stop(sprintf(paste0("jaba: the null value of `%s` is on the edge of its allowed range, where this statistic has no chi-square ",
      "distribution. Fit the larger model and compare AIC or BIC with anova()"), elements$name[edge[1]]), call. = FALSE)
  }
  elements <- elements[!is.na(elements$at), ]
  if (nrow(elements) == 0) stop("jaba: all new parameters are fixed, so there is nothing to test", call. = FALSE)
  d <- elements$at
  at <- settled_curves(whole, fr, if (information == "expected") "xpd" else "auto")
  fr <- at$fr
  # 停在折點上的參數（pmin(a, 1) 的 a 剛好是 1）沒有分數，也沒有資訊：當成已知的，和它停在那裡一樣。
  # 新參數的虛無值在折點上時，概似在那裡沒有導數，不能檢定
  bent <- replace(frame_creases(whole, fr, at$curves), d, "")
  new_bent <- frame_creases(whole, fr, at$curves, at_top = FALSE)[d]
  if (any(new_bent == "bend")) {
    stop(sprintf(paste0("jaba: the null value of `%s` lies on a bend of the larger model (pmax(), abs(), ifelse()), where the likelihood has a ",
      "different slope on each side. Fit the larger model and compare the two with anova()"), elements$name[which(new_bent == "bend")[1]]), call. = FALSE)
  }
  warn_crease(fr$names, bent, "the test leaves out ", "The other parameters are tested as if it were known. Compare with the larger model by anova()")
  curves <- leave_out(at$curves, nzchar(bent))
  latent <- length(node_vars(fr$setup)) > 0
  info <- if (information == "expected" && latent) expected_information(fr, curves$size / 10)
  type <- if (is.null(info)) "observed" else "expected"
  if (is.null(info)) info <- -frame_hessian(fr, curves = curves, louis = at$louis)$hessian
  score <- unname(fr$gradient())
  S <- unit_scores(fr$unit_loglik, fr$v0, curves$size / 10)
  if (!all(is.finite(info)) || !all(is.finite(score)) || !all(is.finite(S))) {
    stop("jaba: the log-likelihood of the larger model is not finite near the null values", call. = FALSE)
  }
  # 概似沒讀到的舊參數（先驗的超參數）沒有資訊，不扣
  n <- setdiff(seq_len(fr$p), d)
  n <- n[!curves$flat[n]]
  if (length(n) > 0) {
    # 對角先化成 1，各參數的單位才不影響反矩陣
    size <- 1 / sqrt(abs(diag(info)[n]))
    A <- tryCatch(size * solve(info[n, n, drop = FALSE] * outer(size, size), size * info[n, d, drop = FALSE]), error = function(e) {
      stop("jaba: the information matrix of the fitted model is singular, so its parameters are not all identified", call. = FALSE)
    })
    W <- info[d, d, drop = FALSE] - info[d, n, drop = FALSE] %*% A
    # 舊參數的分數在解上是 0，這裡扣掉收斂剩下的一點
    s <- score[d] - drop(crossprod(A, score[n]))
    left <- qr.resid(qr(S[, n, drop = FALSE]), S[, d, drop = FALSE])
  } else {
    W <- info[d, d, drop = FALSE]
    s <- score[d]
    left <- S[, d, drop = FALSE]
  }
  W <- (W + t(W)) / 2
  # 每個方向剩下多少：和沒有舊參數時的分數比，不受資料的單位影響
  size <- colSums(S[, d, drop = FALSE]^2)
  live <- size > 1e-12 * max(size) & size > 0
  if (!any(live)) stop("jaba: the data have no information about the new parameters", call. = FALSE)
  scale <- ifelse(live, 1 / sqrt(size), 0)
  E <- eigen(crossprod(sweep(left, 2, scale, "*")), symmetric = TRUE)
  # 沒有資訊的元素與被吸收的方向拿掉，剩下的是和它們垂直的方向
  drop <- cbind(diag(length(d))[, !live, drop = FALSE], (E$vectors * scale)[, E$values <= 1e-6, drop = FALSE])
  drop <- drop[, colSums(drop^2) > 0, drop = FALSE]
  basis <- if (ncol(drop) == 0) diag(length(d)) else qr.Q(qr(drop), complete = TRUE)[, -seq_len(qr(drop)$rank), drop = FALSE]
  if (ncol(basis) == 0) stop("jaba: the parameters of the fitted model already do what the new parameters would do, so there is nothing to test", call. = FALSE)
  statistic <- function(B) {
    WB <- crossprod(B, W %*% B)
    WB <- (WB + t(WB)) / 2
    if (min(eigen(WB, symmetric = TRUE, only.values = TRUE)$values) <= 0) return(NA_real_)
    sB <- crossprod(B, s)
    sum(sB * solve(WB, sB))
  }
  row <- function(test, stat, df, estimate = NA_real_) {
    data.frame(test = test, statistic = stat, df = df, p.value = stats::pchisq(stat, df, lower.tail = FALSE), p.holm = NA_real_, estimate = estimate)
  }
  one <- function(j, name) {
    ok <- all(live[j]) && min(colSums(left[, j, drop = FALSE]^2) / size[j]) > 1e-6
    stat <- if (ok) statistic(diag(length(d))[, j, drop = FALSE]) else NA_real_
    est <- if (length(j) == 1 && !is.na(stat)) {
      v <- fr$v0
      v[d[j]] <- v[d[j]] + s[j] / W[j, j]
      fr$at(v)[[elements$var[j]]][elements$k[j]]
    } else NA_real_
    row(name, stat, length(j), est)
  }
  if (length(d) == 1) {
    out <- one(1, elements$name)
  } else {
    joint <- statistic(basis)
    if (is.na(joint)) {
      stop("jaba: the observed information of the new parameters is not positive definite at the null values. ",
        "The larger model is far from the fitted one, or there are too few persons. ",
        "Use information = \"expected\", or fit the larger model and compare the two with anova()", call. = FALSE)
    }
    groups <- element_groups(elements, alt)
    each <- do.call(rbind, lapply(names(groups), \(g) one(groups[[g]], g)))
    each$p.holm <- stats::p.adjust(each$p.value, "holm")
    out <- rbind(row("all", joint, ncol(basis)), each)
  }
  absorbed <- length(d) - ncol(basis)
  note <- if (length(d) > 1 && absorbed > 0) {
    sprintf("%d of the %d directions carry no information beyond the parameters of the fitted model; `all` tests the other %d", absorbed,
      length(d), ncol(basis))
  }
  out <- cond_test_table(out, alt$title, note)
  attr(out, "score") <- stats::setNames(s, elements$name)
  attr(out, "information_type") <- type
  attr(out, "information") <- matrix(W, length(d), dimnames = list(elements$name, elements$name))
  out
}

# 一個新變數：每個元素一列。幾個長度相同的新變數：同一個索引值的放在一起
element_groups <- function(elements, alt) {
  vars <- unique(elements$var)
  n <- vapply(vars, \(v) length(alt$cm$values[[v]]), 1L)
  if (length(vars) == 1 || length(unique(n)) > 1 || n[1] == 1) {
    return(stats::setNames(as.list(seq_len(nrow(elements))), elements$name))
  }
  groups <- split(seq_len(nrow(elements)), elements$k)
  labels <- alt$cm$labels[[vars[1]]]
  labels <- if (length(labels) == 1) labels[[1]]
  names(groups) <- labels[as.integer(names(groups))] %||% paste(alt$by %||% "element", names(groups))
  groups
}
