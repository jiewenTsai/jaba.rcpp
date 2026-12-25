# 沒有宣告模型的演算法：自己寫的 Gibbs 掃描與 EM ----------------------------------------------
#
# 步驟是有名字的一串函數，一個引數 ctx，讀寫 ctx$values；回呼也一樣。和 set_step()、cond_callback()
# 是同一套規則（R/fit.R 的 new_ctx()、ctx_hook()、check_values()），所以寫過一種就會另一種。
# 差別只在沒有模型：變數就是 init 裡的名字，資料是 data。

#' Run your own Gibbs sampler
#'
#' `cond_sampler()` runs a sampler that you write yourself, without a model.
#' You give the starting values and the steps of one sweep; it runs the loop,
#' stores the draws and gives the same result as [cond_gibbs()], so
#' `summary()`, `coef()` and the plots work on it.
#'
#' A step is a function of `ctx`, as in [set_step()]. It reads the current
#' values from `ctx$values`, the data from `ctx$data`, and writes the new
#' values back. The steps run in the order of the list. In `ctx` are also
#' `iter`, `burn` (`TRUE` during burn-in), `n_iter`, `n_burn`, `step`,
#' `log(name, value)`, `stop`, and `memory`, a list that is kept from sweep to
#' sweep. A Metropolis-Hastings step can write
#' `ctx$accept <- c(accepted, proposed)`; `fit$accept` then has the rates of the
#' sweeps after burn-in.
#'
#' Without a model nothing checks whether the steps draw from the right
#' distribution. Test them with [cond_geweke()]: it needs a function that draws the
#' parameters from the prior and one that simulates data. When the model can be written with
#' [jaba.ir::jaba_model()], use [cond_setup()] and [set_step()]: then
#' `cond_geweke(setup)` does this from the model.
#'
#' @param init Starting values: a named list with every variable that the
#'   steps change, or a function of `chain` that returns such a list, or an
#'   unnamed list with one such list per chain.
#' @param steps A named list of functions of `ctx`, the steps of one sweep.
#' @param data A named list. Steps find it in `ctx$data`.
#' @param monitor Variables to store; by default all of them.
#' @param n_iter,n_burn Number of sweeps after burn-in, and of burn-in sweeps.
#' @param chains Number of chains.
#' @param thin Keep every `thin`-th sweep.
#' @param keep_mean Variables whose posterior mean and standard deviation are
#'   computed without storing the draws; they are in `fit$mean`.
#' @param callbacks A callback from [cond_callback()] or a list of them.
#' @return An object of class `jaba_cond_gibbs`; see [cond_gibbs()] and
#'   [jaba-methods].
#' @seealso [cond_draw_pg()] and [cond_draw_tnorm()] for draws, [cond_em()]
#'   for your own EM algorithm.
#' @examples
#' # y ~ normal(mu, 1 / sqrt(tau)), mu ~ normal(0, 10), tau ~ gamma(1, 1)
#' set.seed(1)
#' y <- rnorm(50, 3, 2)
#' fit <- cond_sampler(
#'   init = list(mu = 0, tau = 1),
#'   data = list(y = y),
#'   steps = list(
#'     mu = function(ctx) {
#'       y <- ctx$data$y
#'       tau <- ctx$values$tau
#'       prec <- length(y) * tau + 1 / 10^2
#'       ctx$values$mu <- rnorm(1, tau * sum(y) / prec, 1 / sqrt(prec))
#'     },
#'     tau = function(ctx) {
#'       r <- ctx$data$y - ctx$values$mu
#'       ctx$values$tau <- rgamma(1, 1 + length(r) / 2, 1 + sum(r^2) / 2)
#'     }
#'   ),
#'   n_iter = 1000, n_burn = 200)
#' summary(fit)
#' @export
cond_sampler <- function(init, steps, data = list(), monitor = NULL, n_iter = 2000, n_burn = 1000, chains = 1, thin = 1,
                         keep_mean = NULL, callbacks = list()) {
  steps <- check_own_steps(steps)
  callbacks <- check_callbacks(callbacks)
  whole <- function(x, name, least) {
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < least || x != round(x)) {
      stop(sprintf("jaba: `%s` must be one whole number, %d or more", name, least), call. = FALSE)
    }
    as.integer(x)
  }
  n_iter <- whole(n_iter, "n_iter", 1)
  n_burn <- whole(n_burn, "n_burn", 0)
  chains <- whole(chains, "chains", 1)
  thin <- whole(thin, "thin", 1)
  if (n_iter %/% thin < 2) {
    stop(sprintf("jaba: n_iter = %d with thin = %d keeps fewer than 2 draws of each chain", n_iter, thin), call. = FALSE)
  }
  per_chain <- is.list(init) && is.null(names(init)) && length(init) > 0 && all(vapply(init, is.list, logical(1)))
  if (per_chain && length(init) != chains) {
    stop(sprintf("jaba: `init` holds %d sets of starting values but `chains` is %d", length(init), chains), call. = FALSE)
  }
  runs <- lapply(seq_len(chains), \(k) {
    start <- if (is.function(init)) init(k) else if (per_chain) init[[k]] else init
    sampler_chain(own_model(start, data), steps, monitor, n_iter, n_burn, thin, keep_mean, callbacks)
  })
  fits <- lapply(runs, `[[`, "fit")
  out <- if (chains > 1) gibbs_combine(fits) else fits[[1]]
  out$records <- if (chains > 1) lapply(fits, `[[`, "records") else out$records
  if (length(keep_mean) > 0) out$mean <- loop_means(lapply(runs, `[[`, "sums"))
  out
}

sampler_chain <- function(own, steps, monitor, n_iter, n_burn, thin, keep_mean, callbacks) {
  monitor <- monitor %||% own$est_vars
  for (v in setdiff(c(monitor, keep_mean), own$est_vars)) {
    stop(sprintf("jaba: `%s` is not one of the variables in `init`.%s", v, did_you_mean(v, own$est_vars)), call. = FALSE)
  }
  ctx <- new_ctx(own, NULL, "gibbs", callbacks)
  ctx$n_iter <- n_iter
  ctx$n_burn <- n_burn
  ctx$burn <- n_burn > 0
  ctx$memory <- list()
  hook <- function(name, values) check_values(own, values, ctx_hook(ctx, name, values), name)
  values <- hook("on_fit_begin", own$values)
  names <- unlist(lapply(monitor, \(v) elem_names(v, length(values[[v]]))))
  draws <- matrix(NA_real_, n_iter %/% thin, length(names), dimnames = list(NULL, names))
  sums <- lapply(stats::setNames(nm = keep_mean), \(v) list(n = 0, mean = 0, ss = 0))
  accept <- list()
  kept <- 0L
  for (it in seq_len(n_burn + n_iter)) {
    ctx$iter <- it
    ctx$burn <- it <= n_burn
    values <- hook("on_iter_begin", values)
    for (s in names(steps)) {
      ctx$accept <- NULL
      values <- run_own_step(ctx, own, s, steps[[s]], values, hook)
      if (length(ctx$accept) == 2 && !ctx$burn) accept[[s]] <- (accept[[s]] %||% c(0, 0)) + ctx$accept
    }
    values <- hook("on_iter_end", values)
    if (!ctx$burn) {
      if ((it - n_burn) %% thin == 0) {
        kept <- kept + 1L
        if (length(names) > 0) draws[kept, ] <- unlist(values[monitor], use.names = FALSE)
      }
      for (v in keep_mean) sums[[v]] <- running_mean(sums[[v]], as.vector(values[[v]]))
    }
    if (isTRUE(ctx$stop)) break
  }
  rates <- vapply(accept, \(x) x[1] / x[2], numeric(1))
  fit <- structure(list(draws = draws[seq_len(kept), , drop = FALSE], accept = rates, values = values[own$est_vars],
    steps = names(steps)), class = "jaba_cond_gibbs")
  if (length(ctx$records) > 0) fit$records <- ctx_records(ctx)
  ctx$fit <- fit
  ctx_hook(ctx, "on_fit_end")
  list(fit = ctx$fit, sums = sums)
}

running_mean <- function(acc, x) {
  n <- acc$n + 1
  d <- x - acc$mean
  m <- acc$mean + d / n
  list(n = n, mean = m, ss = acc$ss + d * (x - m))
}

# 各鏈的累計合成一個：平均與標準差
loop_means <- function(sums) {
  vars <- names(sums[[1]])
  lapply(stats::setNames(nm = vars), \(v) {
    total <- Reduce(function(a, b) {
      n <- a$n + b$n
      if (n == 0) return(a)
      d <- b$mean - a$mean
      list(n = n, mean = a$mean + d * b$n / n, ss = a$ss + b$ss + d^2 * a$n * b$n / n)
    }, lapply(sums, `[[`, v))
    data.frame(mean = total$mean, sd = sqrt(total$ss / max(total$n - 1, 1)), row.names = elem_names(v, length(total$mean)))
  })
}

# ---- 兩個迴圈共用 -----------------------------------------------------------------------

# init 與 data 包成 new_ctx() 與 check_values() 認得的樣子：要估的變數、目前的值、資料的環境
own_model <- function(init, data) {
  if (!is.list(init) || length(init) == 0 || is.null(names(init)) || any(names(init) == "") || anyDuplicated(names(init))) {
    stop("jaba: `init` must be a named list with one entry per variable, like list(a = rep(1, 5), b = rep(0, 5))", call. = FALSE)
  }
  bad <- Filter(\(v) !is.numeric(init[[v]]) || length(init[[v]]) == 0 || !all(is.finite(init[[v]])), names(init))
  if (length(bad) > 0) stop(sprintf("jaba: `init$%s` must be finite numbers", bad[1]), call. = FALSE)
  if (!is.list(data) || (length(data) > 0 && (is.null(names(data)) || any(names(data) == "")))) {
    stop("jaba: `data` must be a named list", call. = FALSE)
  }
  both <- intersect(names(init), names(data))
  if (length(both) > 0) stop(sprintf("jaba: `%s` is in `init` and in `data`; give one of them another name", both[1]), call. = FALSE)
  list(est_vars = names(init), values = init, input_env = list2env(data, parent = emptyenv()))
}

check_own_steps <- function(steps) {
  ok <- is.list(steps) && length(steps) > 0 && !is.null(names(steps)) && all(names(steps) != "") && !anyDuplicated(names(steps))
  if (!ok || !all(vapply(steps, \(f) is.function(f) && length(formals(f)) >= 1, logical(1)))) {
    stop("jaba: `steps` must be a named list of functions of `ctx`, like list(b = function(ctx) ctx$values$b <- ...)", call. = FALSE)
  }
  steps
}

check_callbacks <- function(callbacks) {
  if (inherits(callbacks, "jaba_cond_callback")) callbacks <- list(callbacks)
  if (!all(vapply(callbacks, inherits, logical(1), "jaba_cond_callback"))) {
    stop("jaba: `callbacks` must come from cond_callback()", call. = FALSE)
  }
  callbacks
}

# 一個步驟，前後各一個回呼
run_own_step <- function(ctx, own, name, run, values, hook) {
  ctx$step <- name
  values <- hook("on_step_begin", values)
  ctx$values <- values
  run(ctx)
  values <- check_values(own, values, ctx$values, name)
  hook("on_step_end", values)
}

# ---- EM -------------------------------------------------------------------------------

#' Run your own EM algorithm
#'
#' `cond_em()` runs an EM (or ECM) algorithm that you write yourself, without
#' a model. You give the starting values, the steps of one iteration and the
#' marginal log-likelihood; it runs the loop, speeds it up (SQUAREM), computes
#' standard errors from the numerical Hessian, and checks the steps.
#'
#' A step is a function of `ctx`, as in [set_step()]: it reads
#' `ctx$values` and `ctx$data`, and writes new parameter values to
#' `ctx$values`. An E step can leave anything for the M steps in `ctx`, for
#' example `ctx$weights <- ...`. `loglik` and `log_prior` are also functions
#' of `ctx`, which return one number for the values in `ctx$values`.
#'
#' The checks tell whether the steps belong to the log-likelihood. There is a
#' warning when
#' * the objective (`loglik` plus `log_prior`) goes down in an iteration. EM
#'   never does that;
#' * the slope of the objective is not 0 at the end. Then the algorithm
#'   stopped at a point that is not a maximum, which means that an M step is
#'   wrong. The message names the parameters;
#' * the steps change nothing;
#' * a step stores `ctx$loglik <- ...`, the log-likelihood that the E step
#'   computes, and it differs from `loglik` at the values the iteration started
#'   from. The two then belong to different values or to different models.
#'
#' [cond_check_ecm()] runs more checks on the result: every step on its own, from
#' random values, and the whole algorithm from other starts.
#'
#' Give `log_prior` for posterior modes. `logLik()`, `AIC()` and `BIC()` use
#' the log-likelihood without it.
#'
#' @param init Starting values: a named list with every parameter.
#' @param steps A named list of functions of `ctx`, the E and M steps of one
#'   iteration.
#' @param loglik A function of `ctx`: the marginal log-likelihood at
#'   `ctx$values`.
#' @param data A named list. Steps find it in `ctx$data`.
#' @param log_prior A function of `ctx`: the log prior density at
#'   `ctx$values`, or `NULL` for maximum likelihood.
#' @param positive Names of the parameters that are positive, such as standard
#'   deviations. Acceleration, standard errors and intervals use their
#'   logarithm.
#' @param accelerate `TRUE` uses SQUAREM. It only accepts steps that raise the
#'   objective.
#' @param se `TRUE` computes standard errors. `FALSE` saves the Hessian, which
#'   needs about `2 p^2` values of `loglik` for `p` parameters.
#' @param tol Stop when the objective changes by less than `tol`.
#' @param max_iter Largest number of iterations.
#' @param nobs Number of persons, for `BIC()`.
#' @param callbacks A callback from [cond_callback()] or a list of them.
#' @return An object of class `jaba_cond_em`: a list with `values`,
#'   `objective` (one number per iteration), `converged`, `iterations`,
#'   `vcov`, `gradient` (on the logarithmic scale for `positive` parameters),
#'   and `records` (from `ctx$log()`). Methods: `coef()`, `vcov()`,
#'   `confint()`, `logLik()`, `summary()`.
#' @seealso [cond_nodes()] and the functions on that page: the pieces of an EM
#'   algorithm for an item response model.
#' @examples
#' # Two groups of normal data with known means 0 and 3: the share of the second
#' set.seed(1)
#' x <- c(rnorm(70), rnorm(30, 3))
#' fit <- cond_em(
#'   init = list(p = 0.5),
#'   data = list(x = x),
#'   steps = list(
#'     E = function(ctx) {
#'       d <- cbind((1 - ctx$values$p) * dnorm(ctx$data$x), ctx$values$p * dnorm(ctx$data$x, 3))
#'       ctx$weights <- d / rowSums(d)
#'       ctx$loglik <- sum(log(rowSums(d)))
#'     },
#'     p = function(ctx) ctx$values$p <- mean(ctx$weights[, 2])
#'   ),
#'   loglik = function(ctx) {
#'     p <- ctx$values$p
#'     sum(log((1 - p) * dnorm(ctx$data$x) + p * dnorm(ctx$data$x, 3)))
#'   })
#' summary(fit)
#' @export
cond_em <- function(init, steps, loglik, data = list(), log_prior = NULL, positive = NULL, accelerate = TRUE, se = TRUE,
                    tol = 1e-8, max_iter = 1000, nobs = NULL, callbacks = list()) {
  steps <- check_own_steps(steps)
  callbacks <- check_callbacks(callbacks)
  own <- own_model(init, data)
  if (missing(loglik) || !is.function(loglik) || length(formals(loglik)) < 1) {
    stop("jaba: `loglik` must be a function of `ctx` that returns the marginal log-likelihood at ctx$values", call. = FALSE)
  }
  if (!is.null(log_prior) && (!is.function(log_prior) || length(formals(log_prior)) < 1)) {
    stop("jaba: `log_prior` must be a function of `ctx`, or NULL", call. = FALSE)
  }
  unknown <- setdiff(positive, own$est_vars)
  if (length(unknown) > 0) {
    stop(sprintf("jaba: `positive` names `%s`, which is not in `init`.%s", unknown[1], did_you_mean(unknown[1], own$est_vars)), call. = FALSE)
  }
  for (v in positive) if (any(init[[v]] <= 0)) stop(sprintf("jaba: `init$%s` must be positive", v), call. = FALSE)
  # 和模型的區塊同樣的欄位，所以無界尺度與 SQUAREM 直接用 R/ecm.R、R/fit_frame.R 的
  blocks <- lapply(own$est_vars, \(v) list(var = v, n_elem = length(init[[v]]), update = "own",
    support = if (v %in% positive) c(0, Inf) else c(-Inf, Inf)))
  ctx <- new_ctx(own, NULL, "ecm", callbacks)
  # 另一個 ctx：算目標函數時不動到使用者的步驟留在 ctx 裡的東西
  side <- new_ctx(own, NULL, "ecm")
  one <- function(f, name, values) {
    side$values <- values
    x <- f(side)
    if (!is.numeric(x) || length(x) != 1) stop(sprintf("jaba: `%s` must return one number", name), call. = FALSE)
    x
  }
  value_at <- function(values) one(loglik, "loglik", values) + if (is.null(log_prior)) 0 else one(log_prior, "log_prior", values)
  evaluate <- function(values) list(values = values, objective = value_at(values))
  hook <- function(name, values) check_values(own, values, ctx_hook(ctx, name, values), name)
  found <- new.env(parent = emptyenv())
  found$drop <- 0
  found$moved <- FALSE
  step <- function(state, trial = FALSE) {
    ctx$iter <- ctx$iter + 1L
    ctx$objective <- state$objective
    ctx$loglik <- NULL
    values <- hook("on_iter_begin", state$values)
    for (s in names(steps)) values <- run_own_step(ctx, own, s, steps[[s]], values, hook)
    for (v in positive) if (any(values[[v]] <= 0)) {
      stop(sprintf("jaba: the steps made `%s` zero or negative, but it is in `positive`", v), call. = FALSE)
    }
    if (is.null(found$loglik) && is.numeric(ctx$loglik)) found$loglik <- list(own = one(loglik, "loglik", state$values), step = ctx$loglik)
    if (!identical(values, state$values)) found$moved <- TRUE
    new <- evaluate(values)
    ctx$objective <- new$objective
    after <- hook("on_iter_end", values)
    if (!identical(after, values)) return(evaluate(after))
    fall <- state$objective - new$objective
    if (!is.finite(new$objective) || fall > found$drop) {
      found$drop <- if (is.finite(new$objective)) fall else Inf
      found$at <- ctx$iter
    }
    new
  }
  start <- evaluate(hook("on_fit_begin", own$values))
  if (!is.finite(start$objective)) stop("jaba: `loglik` is not finite at the starting values", call. = FALSE)
  halt <- \() isTRUE(ctx$stop)
  run <- if (accelerate) ecm_squarem(start, step, evaluate, blocks, max_iter, tol, halt = halt) else
    ecm_plain(start, step, max_iter, tol, \(v) ecm_pack(blocks, v), halt = halt)
  values <- run$state$values[own$est_vars]
  names <- unlist(lapply(own$est_vars, \(v) elem_names(v, length(values[[v]]))))
  out <- list(values = values, objective = run$trace, loglik = one(loglik, "loglik", values), converged = run$converged && found$moved,
    iterations = length(run$trace) - 1L, prior = if (is.null(log_prior)) "ml" else "map", positive = positive, nobs = nobs, names = names)
  # cond_check_ecm() 要再跑步驟
  out$algorithm <- list(steps = steps, loglik = loglik, log_prior = log_prior, data = data, tol = tol, max_iter = max_iter)
  out <- c(out, em_curvature(blocks, values, value_at, names, isTRUE(se)))
  if (length(ctx$records) > 0) out$records <- ctx_records(ctx)
  out <- structure(out, class = "jaba_cond_em")
  em_report(out, found, max_iter, halt())
  ctx$fit <- out
  ctx_hook(ctx, "on_fit_end")
  ctx$fit
}

# 停下來的地方的梯度與 Hessian（無界尺度，中央差分）。se = FALSE 時只算對角線。
# gain 是每個參數「一步牛頓還能讓目標增加多少」，不受單位影響
em_curvature <- function(blocks, values, value_at, names, full) {
  s <- free_space(blocks, values)
  u <- s$u
  p <- length(u)
  f <- function(d) value_at(ecm_unpack(blocks, u + d, values))
  h <- 1e-3
  unit <- \(i, x = h) replace(numeric(p), i, x)
  f0 <- f(numeric(p))
  up <- vapply(seq_len(p), \(i) f(unit(i)), numeric(1))
  down <- vapply(seq_len(p), \(i) f(unit(i, -h)), numeric(1))
  # 梯度用較小的步長，三次項才不會被當成梯度
  g <- vapply(seq_len(p), \(i) (f(unit(i, 1e-4)) - f(unit(i, -1e-4))) / 2e-4, numeric(1))
  H <- diag((up - 2 * f0 + down) / h^2, p)
  names(g) <- names
  out <- list(gradient = g)
  if (!full) {
    out$gain <- ifelse(diag(H) < 0, -g^2 / (2 * diag(H)), abs(g))
    return(out)
  }
  for (i in seq_len(p)) for (j in seq_len(i - 1)) {
    H[i, j] <- H[j, i] <- (f(unit(i) + unit(j)) - f(unit(i) - unit(j)) - f(unit(j) - unit(i)) + f(-unit(i) - unit(j))) / (4 * h^2)
  }
  R <- tryCatch(suppressWarnings(chol(-H)), error = \(e) NULL)
  if (is.null(R) || !all(is.finite(R)) || rcond(R) < 1e-8) {
    flat <- names[!is.finite(diag(H)) | diag(H) > -1e-6]
    return(c(out, list(singular = if (length(flat) > 0) flat else names, gain = ifelse(diag(H) < 0, -g^2 / (2 * diag(H)), abs(g)))))
  }
  V <- chol2inv(R)
  # 原尺度：log 尺度的變異數乘上值的平方
  x <- unlist(values, use.names = FALSE)
  d <- ifelse(unlist(lapply(blocks, \(b) rep(b$support[1] == 0, b$n_elem))), x, 1)
  c(out, list(vcov = structure(V * outer(d, d), dimnames = list(names, names)), gain = as.numeric(g * (V %*% g)) / 2))
}

em_report <- function(fit, found, max_iter, stopped) {
  size <- max(1, abs(utils::tail(fit$objective, 1)))
  some <- \(x) paste(c(utils::head(x, 5), if (length(x) > 5) "..."), collapse = ", ")
  l <- found$loglik
  if (!is.null(l) && !isTRUE(abs(l$own - l$step) <= 1e-6 * max(1, abs(l$own)))) {
    warning(sprintf(paste0("jaba: ctx$loglik from your steps is %.4f, but `loglik` gives %.4f at the values the iteration started from. ",
      "Compute ctx$loglik in the E step, before the M steps change ctx$values"), l$step, l$own), call. = FALSE)
  }
  if (!found$moved) {
    warning("jaba: the steps of cond_em() did not change any parameter. Write the new values to ctx$values, like ctx$values$b <- ...", call. = FALSE)
  }
  if (found$drop > 1e-8 * size) {
    warning(sprintf(paste0("jaba: the objective went down by %.3g in iteration %d. EM never lowers it, so a step does not belong to ",
      "`loglik`%s. Check the E step and the M steps"), found$drop, found$at, if (fit$prior == "map") " and `log_prior`" else ""), call. = FALSE)
  }
  if (!fit$converged && found$moved && !stopped) {
    warn_as("jaba_not_converged", sprintf("cond_em() did not converge in %d iterations (converged = FALSE). Use a larger `max_iter`", fit$iterations))
  }
  if (!is.null(fit$singular)) {
    warning(sprintf("jaba: the Hessian of the objective is not negative definite, so there are no standard errors. Look at %s",
      some(fit$singular)), call. = FALSE)
  }
  bad <- fit$names[!is.finite(fit$gain) | fit$gain > 0.005]
  if (length(bad) > 0 && !stopped && (fit$converged || !found$moved)) {
    warning(sprintf(paste0("jaba: the result is not a maximum of the objective: it still goes up when %s changes. The M step for it is wrong, ",
      "or it does not belong to `loglik`%s"), some(bad), if (fit$prior == "map") " and `log_prior`" else ""), call. = FALSE)
  }
}

#' @rdname cond_em
#' @param object,x A fit from `cond_em()`.
#' @param ... Not used.
#' @export
coef.jaba_cond_em <- function(object, ...) stats::setNames(unlist(object$values, use.names = FALSE), object$names)

#' @rdname cond_em
#' @export
vcov.jaba_cond_em <- function(object, ...) {
  if (is.null(object$vcov)) {
    stop(if (is.null(object$singular)) "jaba: no standard errors were computed; use cond_em(se = TRUE)" else
      "jaba: there are no standard errors, because the Hessian is not negative definite", call. = FALSE)
  }
  object$vcov
}

#' @rdname cond_em
#' @export
logLik.jaba_cond_em <- function(object, ...) {
  if (!isTRUE(object$converged)) warning("jaba: cond_em() did not converge, so logLik() is not at a maximum", call. = FALSE)
  structure(object$loglik, df = length(object$names), nobs = object$nobs, class = "logLik")
}

#' @rdname cond_em
#' @export
BIC.jaba_cond_em <- function(object, ...) {
  stats::nobs(object)
  stats::BIC(stats::logLik(object))
}

#' @rdname cond_em
#' @export
nobs.jaba_cond_em <- function(object, ...) {
  object$nobs %||% stop("jaba: BIC() needs the number of persons: cond_em(nobs = )", call. = FALSE)
}

#' @rdname cond_em
#' @param parm Names or positions of the elements; all by default.
#' @param level Confidence level. Intervals of `positive` parameters are
#'   computed for the logarithm.
#' @export
confint.jaba_cond_em <- function(object, parm, level = 0.95, ...) {
  x <- stats::coef(object)
  se <- sqrt(diag(stats::vcov(object)))
  z <- stats::qnorm(0.5 + level / 2)
  positive <- unlist(lapply(names(object$values), \(v) rep(v %in% object$positive, length(object$values[[v]]))))
  bound <- \(s) ifelse(positive, x * exp(s * z * se / x), x + s * z * se)
  out <- cbind(bound(-1), bound(1))
  dimnames(out) <- list(names(x), sprintf("%g %%", 100 * c(0.5 - level / 2, 0.5 + level / 2)))
  if (missing(parm)) out else out[parm, , drop = FALSE]
}

#' @rdname cond_em
#' @export
summary.jaba_cond_em <- function(object, level = 0.95, ...) {
  x <- stats::coef(object)
  out <- data.frame(par = names(x), estimate = unname(x), se = NA_real_, lower = NA_real_, upper = NA_real_)
  if (!is.null(object$vcov)) {
    ci <- stats::confint(object, level = level)
    out$se <- unname(sqrt(diag(object$vcov)))
    out$lower <- unname(ci[, 1])
    out$upper <- unname(ci[, 2])
  }
  as_cond_table(out)
}

#' @rdname cond_em
#' @export
print.jaba_cond_em <- function(x, ...) {
  cat(sprintf("jaba EM with your own steps (%s): %d iterations, converged = %s, log-likelihood %.4f\n",
    if (x$prior == "map") "posterior mode" else "maximum likelihood", x$iterations, x$converged, x$loglik))
  print(summary(x))
  invisible(x)
}
