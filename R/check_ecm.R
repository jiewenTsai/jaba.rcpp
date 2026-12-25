# ECM 結果的檢查：單調、梯度、用 optim() 再找一次、界上的導數、格點、壓縮 ------------

#' Checks of an ECM fit
#'
#' * `monotone`: the smallest change of the objective between iterations
#'   (it must not be below `-1e-8`);
#' * `gradient`: the largest absolute numerical gradient of the marginal
#'   objective over the free (not at a bound) elements;
#' * `optim`: the objective and the largest parameter difference after
#'   `stats::optim()` (BFGS on the unconstrained scale) starts from the ECM
#'   solution and maximizes the same marginal objective;
#' * `bound_gradient`: the largest one-sided derivative, from the bound into the
#'   allowed range, over the elements that end on a bound. At a maximum it is
#'   not above 0;
#' * `node_spacing`: the largest distance between quadrature nodes in posterior
#'   standard deviations (above 1.5 the integral is not accurate, above 2 the
#'   standard errors are not usable);
#' * `grid_change`: how much the objective moves on a finer grid;
#' * `rows_wrong`: the number of data rows that are not in the objective exactly
#'   once;
#' * `collapse_diff`: the difference between the objective with and without
#'   merging persons;
#' * `unbounded`: the number of data variables whose standard deviation goes to 0
#'   (`fit$unbounded` has their names), where the likelihood has no maximum.
#'
#' @param fit A result of [cond_ecm()].
#' @return A list with the entries above. `node_spacing`, `grid_change` and
#'   `collapse_diff` are `NA` when they do not apply.
#' @export
cond_check_ecm <- function(fit) {
  if (inherits(fit, "jaba_cond_cml")) {
    b <- fit$plan$.cml
    pack <- \(values) unlist(lapply(b$vars, \(v) to_free(values[[v]][b$free[[v]]], sup_at(b$support[[v]], b$free[[v]]))))
    unpack <- function(u) {
      values <- fit$values
      at <- 0
      for (v in b$vars) {
        idx <- which(b$free[[v]])
        values[[v]][idx] <- from_free(u[at + seq_along(idx)], sup_at(b$support[[v]], idx))
        at <- at + length(idx)
      }
      values
    }
    u0 <- pack(fit$values)
    f <- \(u) { val <- cml_logpost(fit$cm, unpack(u), prior = fit$prior == "map"); if (is.finite(val)) val else -1e300 }
    none <- list(bound_gradient = 0, node_spacing = NA_real_, grid_change = NA_real_, rows_wrong = 0,
      collapse_diff = NA_real_, unbounded = 0)
    if (length(u0) == 0) return(c(list(monotone = 0, gradient = 0, optim_gain = 0, optim_diff = 0), none))
    opt <- stats::optim(u0, f, method = "BFGS", control = list(fnscale = -1, reltol = 1e-14, maxit = 500))
    x0 <- unlist(fit$values[b$vars], use.names = FALSE)
    x1 <- unlist(unpack(opt$par)[b$vars], use.names = FALSE)
    return(c(list(monotone = 0, gradient = fit$gradient, optim_gain = opt$value - f(u0), optim_diff = max(abs(x1 - x0))), none))
  }
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  blocks <- fit$plan[setup$params]
  # 停在範圍上的元素（bounds，無界尺度是 ±Inf）固定不動，只檢查其他元素
  space <- free_space(blocks, fit$values)
  u_hat <- space$u
  free <- space$free
  unpack <- function(u) ecm_unpack(blocks, u, fit$values, ordered_free = TRUE)
  monotone <- if (length(fit$objective) > 1) min(diff(fit$objective)) else 0
  value_at <- function(values) ecm_objective(cm, setup, values)$value
  chk <- fit$grid_check
  rows <- fit$rows_used
  more <- list(
    bound_gradient = bound_gradient(blocks, fit$values, value_at),
    node_spacing = if (is.null(chk)) NA_real_ else if (isTRUE(chk$collapsed)) Inf else max(chk$spacing),
    grid_change = chk$change %||% NA_real_,
    rows_wrong = if (is.null(rows)) NA_real_ else sum(abs(rows$used - rows$times)),
    collapse_diff = if (is.null(fit$collapse)) NA_real_ else
      value_at(fit$values) - ecm_objective(fit$cm, fit$setup, fit$values)$value,
    unbounded = length(fit$unbounded)
  )
  if (!any(free)) return(c(list(monotone = monotone, gradient = 0, optim_gain = 0, optim_diff = 0), more))
  objective <- function(u) {
    full <- u_hat
    full[free] <- u
    val <- ecm_objective(cm, setup, unpack(full))$value
    if (is.finite(val)) val else -1e300
  }
  h <- 1e-5
  grad <- numeric(length(u_hat))
  grad[free] <- vapply(seq_len(sum(free)), \(i) {
    e <- replace(numeric(sum(free)), i, h)
    (objective(u_hat[free] + e) - objective(u_hat[free] - e)) / (2 * h)
  }, numeric(1))
  x_hat <- unlist(lapply(blocks, \(b) fit$values[[b$var]]), use.names = FALSE)
  at_bound <- unlist(lapply(blocks, \(b) {
    x <- fit$values[[b$var]]
    if (b$update == "dirichlet") return(unlist(lapply(simplex_rows(b), \(e) rep(any(x[e] < 1e-8), length(e) - 1))))
    if (!is.null(b$ordered_tr)) {
      ab <- logical(length(x))
      lo <- b$ordered_tr$lower
      for (pos_b in b$ordered_tr$blocks) {
        vals <- as.numeric(x)[pos_b]
        if (is.finite(lo)) ab[pos_b[1L]] <- abs(vals[1L] - lo) < 1e-8
        if (length(pos_b) > 1L) ab[pos_b[-1L]] <- diff(vals) < 1e-8
      }
      return(ab)
    }
    # 共變數矩陣在 log-Cholesky 尺度上沒有邊界；特徵值接近 0 才算在邊界
    if (b$update %in% c("invwishart", "wishart")) {
      ev <- eigen(matrix(x, b$dim), symmetric = TRUE, only.values = TRUE)$values
      return(rep(min(ev) < 1e-8, block_n_free(b)))
    }
    abs(x - sup_side(b$support, 1)) < 1e-8 | abs(x - sup_side(b$support, 2)) < 1e-8
  }))
  opt <- tryCatch(stats::optim(u_hat[free], objective, method = "BFGS",
    control = list(fnscale = -1, reltol = 1e-14, maxit = 500)),
    error = function(e) stats::optim(u_hat[free], objective, method = "Nelder-Mead",
      control = list(fnscale = -1, reltol = 1e-14, maxit = 1000)))
  u_opt <- u_hat
  u_opt[free] <- opt$par
  x_opt <- unlist(lapply(blocks, \(b) unpack(u_opt)[[b$var]]), use.names = FALSE)
  interior <- !at_bound & free
  c(list(
    monotone = monotone,
    gradient = if (any(interior)) max(abs(grad[interior])) else 0,
    optim_gain = opt$value - objective(u_hat[free]),
    optim_diff = max(abs(x_opt - x_hat))
  ), more)
}

# 停在界上的元素往範圍裡面走的單邊導數（原尺度），取最大的。Dirichlet 的 0 是把一點機率分給那一類。
# 沒有元素在界上時回傳 0
bound_gradient <- function(blocks, values, value_at) {
  f0 <- value_at(values)
  slope <- function(v, x, h) {
    values[[v]][] <- x
    f <- value_at(values)
    if (is.finite(f)) (f - f0) / h else -Inf
  }
  out <- numeric()
  for (b in blocks) {
    x <- as.numeric(values[[b$var]])
    if (b$update == "dirichlet") {
      for (e in which(x < 1e-8)) {
        h <- 1e-6
        el <- Find(\(r) e %in% r, simplex_rows(b))
        x_h <- replace(x, el, (x[el] + h * (el == e)) / (1 + h))
        out <- c(out, slope(b$var, x_h, h))
      }
      next
    }
    if (!b$update %in% grid_updates || !is.null(b$ordered_tr) || length(x) == 0) next
    free <- rep_len(b$free %||% TRUE, length(x))
    for (side in 1:2) {
      s <- rep_len(sup_side(b$support, side), length(x))
      other <- rep_len(sup_side(b$support, 3 - side), length(x))
      for (e in which(free & is.finite(s) & abs(x - s) < 1e-8 * pmax(1, abs(s)))) {
        h <- 1e-5 * (if (is.finite(other[e])) abs(other[e] - s[e]) else max(1, abs(s[e])))
        out <- c(out, slope(b$var, replace(x, e, s[e] + if (side == 1) h else -h), h))
      }
    }
  }
  if (length(out) == 0) 0 else max(out)
}
