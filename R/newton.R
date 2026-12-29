# 直接最大化邊際目標（牛頓法或擬牛頓法）------------------------------------------------
#
# 和 cond_ecm() 是同一個引擎：同一個目標函數、格點、合併、起始值與最後的檢查，只換掉中間的迴圈
# （ecm_run() 裡 SQUAREM 的位置）。梯度用 EM 的恆等式，Hessian 用 Louis 的公式（marginal_frame()），
# 走法是 stats::nlminb()，在每個區塊的無界尺度上。適應式格點每次求值都重放。

#' Direct maximization of the marginal posterior or likelihood
#'
#' Maximizes the objective of [cond_ecm()] over all parameters at once with
#' [stats::nlminb()], on the unconstrained scale (log or logit of a bounded
#' parameter). The gradient is the expected complete-data score (Fisher's
#' identity) and the Hessian comes from Louis' formula. ECM needs many cheap
#' iterations and never lowers the objective; Newton needs few iterations, but
#' each one costs one pass over the data per parameter. The quadrature, the
#' starting values and the checks after the fit are those of `cond_ecm()`, so the
#' two fits agree. That makes it a check of an ECM fit that does not use any CM
#' step.
#'
#' Every round starts with one ECM iteration. An adaptive grid is placed again
#' for every value of the parameters that is tried.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param prior `"map"` keeps the priors, `"ml"` drops them.
#' @param method `"newton"` (Louis Hessian) or `"quasi-newton"` (gradient only).
#' @param n_nodes,init,bounds,adaptive,analytic,collapse,saddle As in [cond_ecm()].
#' @param max_iter Maximum number of iterations.
#' @param tol Stop when the objective changes by less than `tol`.
#' @return A `jaba_cond_ecm` object with `algorithm` set to the method. `coef()`,
#'   `vcov()`, `logLik()`, `summary()`, [cond_scores()] and the other functions for
#'   ECM fits work on it.
#' @references
#' Glas, C. A. W., and van der Linden, W. J. (2010). Marginal likelihood
#' inference for a model for item responses and response times. *British Journal
#' of Mathematical and Statistical Psychology*, 63, 603-626.
#' @examples
#' set.seed(1)
#' d <- list(person = rep(1:200, 5), item = rep(1:5, each = 200), N = 200, J = 5)
#' d$y <- rbinom(1000, 1, plogis(rnorm(200)[d$person] - seq(-1, 1, length.out = 5)[d$item]))
#' m <- jaba.graph::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   sigma ~ half_normal(2)
#'   theta ~ normal(0, sigma, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(m, d)
#' fit <- cond_newton(cm)
#' coef(fit) - coef(cond_ecm(cm))
#' @export
cond_newton <- function(cm, plan = cond_plan(cm), prior = c("map", "ml"), method = c("newton", "quasi-newton"),
                        n_nodes = NULL, init = NULL, bounds = NULL, max_iter = 200, tol = 1e-8, adaptive = NULL,
                        analytic = TRUE, collapse = TRUE, saddle = TRUE) {
  if (!inherits(cm, "jaba_cond")) stop("jaba: `cm` must come from cond_model()", call. = FALSE)
  if (!is.null(cm$cml)) {
    stop("jaba: cond_newton() is not for conditional ML (cml = ); cond_ecm() already uses Newton steps there", call. = FALSE)
  }
  check_engine(cm, "ecm")
  check_plan(plan, "cond_newton()")
  no_laplace(cm, "cond_newton()", "Use cond_ecm()")
  prior <- match.arg(prior)
  method <- match.arg(method)
  say_held(cm)
  fit_from <- function(init, like = NULL) ecm_fit(cm, plan, prior, n_nodes, max_iter, tol, init, TRUE, adaptive, 6, bounds, FALSE, 1,
    collapse, report = FALSE, analytic = analytic, algorithm = method, like = like)
  fit <- fit_from(init)
  if (isTRUE(saddle)) fit <- ecm_leave_saddle(cm, fit, fit_from)
  ecm_report(fit)
  fit
}

# 一個階段的直接最大化。回傳的內容同 ecm_squarem()。
# 適應式格點在這裡每次求值都重放（marginal_frame() 的作法），所以走得遠時目標函數仍然準。走完回報 stale，
# 讓 ecm_phases() 在新的位置重放格點、再進來確認一次
newton_run <- function(cm, setup, blocks, state, step, evaluate, max_iter, tol, settle, degenerate, still = 1e-5) {
  trace <- state$objective
  n_steps <- 0L
  out <- function(converged, moved = FALSE, left = character()) {
    list(state = state, trace = trace, n_steps = n_steps, n_accepted = 0L, converged = converged, stale = moved,
      history = list(), not_stationary = left)
  }
  # 先走一步 ECM：已經在最大值時就此結束，起始值離得遠時也比較穩
  new <- step(state)
  n_steps <- 1L
  if (went_down(state, new) && degenerate(state, new)) return(out(FALSE))
  done <- isTRUE(abs(new$objective - state$objective) < tol)
  state <- new
  trace <- c(trace, state$objective)
  if (done && is.null(settle(state))) return(out(TRUE))
  for (try in 1:5) {
    if (n_steps >= max_iter) break
    m <- marginal_frame(cm, setup, blocks, state$values, with_jacobian = FALSE)
    if (m$p == 0) break
    seen <- NULL
    at <- function(v) {
      if (!identical(v, seen$v)) seen <<- list(v = v, state = m$lp(v))
      seen$state
    }
    value <- \(v) {
      f <- at(v)$value
      if (is.finite(f)) f else -Inf
    }
    top <- value(m$u0)
    path <- numeric()
    gradient <- function(v) {
      if (!is.finite(value(v))) return(rep(NaN, m$p))
      path <<- c(path, value(v))
      -m$grad(v, weights = at(v)$weights)
    }
    hessian <- if (identical(setup$algorithm, "newton")) \(v) -frozen_hessian(cm, setup, blocks, m, v, at(v)$setup)
    o <- tryCatch(stats::nlminb(m$u0, \(v) -value(v), gradient, hessian,
      control = list(iter.max = max_iter - n_steps, eval.max = 3 * max_iter, rel.tol = max(tol / (1 + abs(top)), 1e-15))),
      error = function(e) NULL)
    if (is.null(o)) break
    n_steps <- n_steps + as.integer(o$iterations)
    better <- is.finite(o$objective) && -o$objective >= top
    if (better) {
      state <- evaluate(m$values_at(o$par))
      trace <- c(trace, path[path > cummax(c(-Inf, path[-length(path)])) & path > trace[length(trace)]])
      if (m$adaptive && max(abs(o$par - m$u0)) > still) return(out(FALSE, moved = n_steps < max_iter))
      if (state$objective > trace[length(trace)]) trace <- c(trace, state$objective)
    }
    left <- settle(state)
    if (is.null(left)) return(out(n_steps < max_iter))
    if (is.null(left$state)) break
    state <- left$state
    trace <- c(trace, state$objective)
  }
  left <- settle(state)
  # 次數用完的不算「走不動」，由呼叫端說 max_iter 不夠
  out(is.null(left) && n_steps < max_iter, left = if (n_steps < max_iter) left$names %||% character() else character())
}

# v 上的 Hessian：格點停在 v 的位置
frozen_hessian <- function(cm, setup, blocks, m, v, placed) {
  setup <- placed %||% setup
  setup$adaptive <- FALSE
  if (m$adaptive) m <- marginal_frame(cm, setup, blocks, m$values_at(v), with_jacobian = FALSE, free = m$free)
  marginal_hessian_louis(m, v) %||% marginal_hessian_dense(m, v)
}
