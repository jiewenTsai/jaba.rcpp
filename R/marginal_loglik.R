# 每次抽樣的邊際對數概似：log p(y_i | 參數)，積分變數（能力、速度）已經積分掉。
# DIC、WAIC、PSIS-LOO（R/fit_indices.R）用它，這樣潛在結構不同的模型才能比較（Merkle, Furr & Rabe-Hesketh, 2019）。
#
# 作法：第 i 次抽樣放回 cm$values，格點重新放在每個人自己的眾數上（從上一次抽樣的眾數出發），再用 ECM 的
# 同一個積分 unit_loglik_at()。節點夠不夠由更密的格點檢查，不夠就加密。

#' Marginal log-likelihood of every person for every draw
#'
#' For posterior draws of [cond_gibbs()], the log-likelihood of each person's
#' data given the parameters, with the variables marked `quadrature()` or
#' `enumerate()` (ability, speed, class) integrated out by the same quadrature
#' as in [cond_ecm()]. The drawn values of these variables are not used.
#'
#' This is the likelihood that DIC, WAIC and leave-one-out cross-validation need
#' to compare models with different latent variables (Merkle, Furr and
#' Rabe-Hesketh, 2019). [cond_fit_indices()] computes them.
#'
#' The model must say what to integrate: `theta ~ normal(0, 1, dim = N) |>
#' quadrature()`. [cond_gibbs()] ignores the mark, so it costs nothing. In a
#' model without a mark every observed row is a unit.
#' Data that do not depend on the integrated variables get one more column per
#' row.
#'
#' The number of nodes is checked against a finer grid at the posterior mean and
#' at four draws (the lowest and the highest likelihood, the first and the
#' last), and raised until no person changes by
#' more than 1e-6. A warning tells when a change is above 0.01.
#'
#' **Quantile models.** The density of `asymmetric_laplace()` has kinks, which nodes do
#' not integrate well. The speed is therefore integrated in closed form, for the two shapes of
#' [rt_model()] (`"cross"` and `"latent"` with `quantile =`) and models like them:
#' `asymmetric_laplace()` times that are linear in a normal speed, or normal times with a
#' speed from `asymmetric_laplace()`. The ability has equally spaced nodes, 81 or more.
#' Other models with `asymmetric_laplace()` are refused with the reason; use
#' `type = "conditional"` in [cond_fit_indices()] for them. The values of two
#' quantiles, or of a quantile model and a model for the mean, cannot be compared.
#'
#' @param fit The result of [cond_gibbs()]. All parameters must be monitored.
#' @param n_draws Number of draws to use, evenly spaced. `Inf` uses all.
#' @param n_nodes Nodes per integrated variable, as in [cond_ecm()]. Chosen
#'   automatically by default.
#' @return A matrix with one row per draw and one column per person. The attribute
#'   `draw` has the row numbers of the draws, `n_nodes` the nodes, and `error`
#'   the largest change of a person's value on a finer grid.
#' @references
#' Merkle, E. C., Furr, D., and Rabe-Hesketh, S. (2019). Bayesian comparison of
#' latent variable models: Conditional versus marginal likelihoods.
#' *Psychometrika*, 84, 802-829. \doi{10.1007/s11336-019-09679-0}
#' @seealso [cond_fit_indices()]
#' @examples
#' set.seed(1)
#' d <- list(person = rep(1:100, 5), item = rep(1:5, each = 100), N = 100, J = 5)
#' d$y <- rbinom(500, 1, plogis(rnorm(100)[d$person] - seq(-1, 1, length.out = 5)[d$item]))
#' m <- jaba.ir::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' draws <- cond_gibbs(cond_model(m, d), n_iter = 300, n_burn = 200)
#' ll <- cond_marginal_loglik(draws, n_draws = 50)
#' dim(ll)
#' @export
cond_marginal_loglik <- function(fit, n_draws = 200, n_nodes = NULL) {
  check_draws(fit, "cond_marginal_loglik()")
  out <- keep_seed(marginal_draws(fit, n_draws, n_nodes))
  structure(out$loglik, draw = out$draw, n_nodes = out$n_nodes, error = out$error)
}

# cond_gibbs() 的結果，而且帶著模型
check_draws <- function(x, what) {
  if (!inherits(x, "jaba_cond_gibbs")) {
    stop(sprintf("jaba: %s needs the draws of cond_gibbs()%s", what,
      if (inherits(x, "jaba_cond_ecm")) ", and this is a cond_ecm() fit" else ""), call. = FALSE)
  }
  if (is.null(x$cm)) stop(sprintf("jaba: %s needs draws that hold their model; run cond_gibbs() on a cond_model()", what), call. = FALSE)
  if (is.null(x$draws) || nrow(x$draws) == 0 || ncol(x$draws) == 0) stop(sprintf("jaba: %s: there are no draws", what), call. = FALSE)
  invisible(x)
}

# 要用的變數每個元素都抽了嗎（固定的不用）。沒抽到的會停在起始值上，數字是錯的
check_monitored <- function(cm, index, vars, extra = "") {
  lost <- Filter(\(v) length(setdiff(seq_along(cm$values[[v]]), c(index[[v]]$element, which(is.finite(cm$fixed[[v]]))))) > 0, vars)
  if (length(lost) == 0) return(invisible())
  stop(sprintf("jaba: the draws do not have all of `%s`. Run cond_gibbs() again with monitor = c(%s)%s", lost[1],
    paste0("\"", paste(vars, collapse = "\", \""), "\""), extra), call. = FALSE)
}

spaced_draws <- function(n, n_draws) {
  if (!is.numeric(n_draws) || length(n_draws) != 1 || is.na(n_draws) || n_draws < 1) {
    stop("jaba: `n_draws` must be one number, 1 or more (Inf uses all draws)", call. = FALSE)
  }
  if (n <= n_draws) seq_len(n) else unique(round(seq(1, n, length.out = n_draws)))
}

draw_mean <- function(fit) t(colMeans(fit$draws))

# 每次抽樣（與事後平均）的邊際對數概似
marginal_draws <- function(fit, n_draws, n_nodes = NULL, tol = 1e-6) {
  cm <- fit$cm
  if (!is.null(cm$cml)) stop("jaba: the marginal likelihood is not available for a model with conditional ML (cml = )", call. = FALSE)
  if (length(cm$gibbs_only) > 0) {
    stop(sprintf("jaba: the marginal likelihood is not available: %s. cond_fit_indices(type = \"conditional\") works",
      gsub("cond_ecm()", "the quadrature", cm$gibbs_only[1], fixed = TRUE)), call. = FALSE)
  }
  quantile <- quantile_frame(cm)
  if (!is.null(quantile)) return(quantile_draws(fit, quantile, n_draws, n_nodes))
  index <- draw_index(cm, colnames(fit$draws))
  mean_row <- draw_mean(fit)
  centre <- values_from_draw(cm, mean_row, 1, index)
  # 格點的起點是事後平均，不是模型的起始值
  at <- cm
  at$values <- centre
  plan <- fit$plan %||% cond_plan(cm)
  for (v in cm$latent$quadrature) {
    if (!cm$ir$decls[[plan[[v]]$prior_decl]]$dist %in% c("dnorm", "dmnorm")) {
      stop(sprintf("jaba: the marginal likelihood is not available: the distribution of `%s` is not normal. cond_fit_indices(type = \"conditional\") works", v),
        call. = FALSE)
    }
  }
  make <- function(n, adaptive = NULL) ecm_setup(at, plan, "ml", n, adaptive)
  # 一維、先驗是常數的變數，格點也跟著每個人走
  setup <- make(n_nodes, if (moving_grid(cm, plan)) TRUE)
  if (isTRUE(setup$kinks)) {
    stop("jaba: the marginal likelihood is not available for this asymmetric_laplace() model: the kinks make the quadrature inaccurate. ",
      "Use cond_fit_indices(type = \"conditional\")", call. = FALSE)
  }
  check_monitored(cm, index, setup$params)
  note_not_integrated(cm, setup)
  adaptive <- !is.null(setup$grid_z) && length(setup$disc_cols) == 0 && is.null(setup$bifactor)
  prepare <- function(n) {
    s <- make(n, adaptive)
    s$adaptive <- adaptive
    s
  }
  others <- if (length(node_vars(setup)) > 0) setup$other_decls
  # 一組參數值：每個單位的對數概似，連同這次的眾數（下一次抽樣從這裡找）
  one <- function(setup, values, from = NULL) {
    if (!is.null(from)) values <- set_joint(setup, values, from)
    s <- place_nodes(cm, setup, values)
    ll <- c(unit_loglik_at(cm, s, values), unlist(lapply(others, \(k) decl_loglik(cm, k, values))))
    list(loglik = as.numeric(ll), mode = if (adaptive) node_centres(s))
  }
  rows <- spaced_draws(nrow(fit$draws), n_draws)
  run <- function(setup) {
    mid <- one(setup, centre)
    last <- mid$mode
    ll <- matrix(NA_real_, length(rows), length(mid$loglik))
    for (i in seq_along(rows)) {
      now <- one(setup, values_from_draw(cm, fit, rows[i], index), last)
      ll[i, ] <- now$loglik
      last <- now$mode
    }
    list(loglik = ll, centre = mid$loglik, mode = mid$mode)
  }
  gap <- function(setup, finer, values, from = NULL) {
    d <- abs(one(setup, values, from)$loglik - one(finer, values, from)$loglik)
    if (all(is.finite(d))) max(d) else Inf
  }
  # 使用者指定了節點數就照用，只檢查
  can_grow <- \(s) is.null(n_nodes) && max(s$n_nodes) < if (adaptive && length(s$cont_cols) == 1) 63 else most_nodes(length(s$cont_cols))
  setup <- prepare(n_nodes)
  error <- 0
  grids <- !is.null(setup$n_nodes)
  if (grids) {
    finer <- finer_grid(setup, prepare)
    error <- gap(setup, finer, centre)
    while (error > tol && can_grow(setup)) {
      setup <- finer
      finer <- finer_grid(setup, prepare)
      error <- gap(setup, finer, centre)
    }
  }
  repeat {
    out <- run(setup)
    if (!grids) break
    total <- rowSums(out$loglik)
    probe <- unique(c(which.min(total), which.max(total), 1L, length(rows)))
    error <- max(error, vapply(probe, \(i) gap(setup, finer, values_from_draw(cm, fit, rows[i], index), out$mode), 1))
    if (error <= tol || !can_grow(setup)) break
    setup <- finer
    finer <- finer_grid(setup, prepare)
    error <- gap(setup, finer, centre)
  }
  if (error > 1e-2) {
    warning(sprintf(paste0("jaba: the quadrature is not accurate: with %s nodes the log-likelihood of one unit changes by %.2g on a finer grid. ",
      "Use more `n_nodes`"), paste(sprintf("%s = %d", names(setup$n_nodes), as.integer(setup$n_nodes)), collapse = ", "), error), call. = FALSE)
  }
  if (any(!is.finite(out$loglik))) {
    warning(sprintf("jaba: the marginal log-likelihood is not finite for %d of the %d draws", sum(rowSums(!is.finite(out$loglik)) > 0),
      length(rows)), call. = FALSE)
  }
  names <- marginal_names(cm, setup, others, length(out$centre))
  colnames(out$loglik) <- names(out$centre) <- names
  list(loglik = out$loglik, centre = out$centre, draw = rows, n_nodes = setup$n_nodes, error = error)
}

# 適應式格點的中心（單位 × 維度）。標準化的節點對稱，所以是節點的平均
node_centres <- function(setup) {
  X <- setup$node_array
  # 一個一維變數時沒有第三維
  if (length(dim(X)) == 2) return(matrix(rowMeans(X)))
  matrix(vapply(seq_len(dim(X)[3]), \(j) rowMeans(X[, , j, drop = FALSE]), numeric(dim(X)[1])), dim(X)[1])
}

# 給定其他變數時正好是常態的變數，3 個節點已經精確，不加密
finer_grid <- function(setup, prepare) {
  n <- setup$n_nodes
  up <- !(isTRUE(setup$adaptive) & names(n) %in% setup$exact_vars)
  n[up] <- finer_nodes(n[up], length(setup$cont_cols))
  prepare(n)
}

marginal_names <- function(cm, setup, others, n) {
  v <- node_vars(setup)
  row_names <- \(ks) unlist(lapply(ks, \(k) elem_names(cm$ir$decls[[k]]$target, length(cm$values[[cm$ir$decls[[k]]$target]]))[cm$elem_of_row[[k]]]))
  if (length(v) == 0) return(row_names(setup$other_decls))
  if (!is.null(setup$bifactor)) v <- v[1]
  extra <- row_names(others)
  c(as.character(unit_column(cm, v[1], n - length(extra))), extra)
}

# 每個人一個值、卻沒有標記的變數：它停在抽到的值上，沒有積分掉
note_not_integrated <- function(cm, setup) {
  v <- node_vars(setup)
  big <- Filter(\(w) length(cm$values[[w]]) > 1, setup$params)
  if (length(v) == 0) {
    if (length(big) > 0) {
      message(sprintf(paste0("jaba: the model marks no variable to integrate, so every observed row is a unit and all variables are taken at ",
        "their drawn values. If one of `%s` belongs to persons, mark it: theta ~ normal(...) |> quadrature()"), paste(big, collapse = "`, `")))
    }
    return(invisible())
  }
  n <- if (is.null(setup$bifactor)) latent_n(setup, cm$values) else setup$bifactor$n_person
  left <- Filter(\(w) length(cm$values[[w]]) == n, big)
  if (length(left) > 0) {
    message(sprintf(paste0("jaba: `%s` has as many elements as there are persons and is not integrated out; it is taken at its drawn values. ",
      "If it belongs to persons, write `%s ~ normal(...) |> quadrature()`"), left[1], left[1]))
  }
}
