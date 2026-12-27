# 使用者寫步驟時用的工具：群移動、MALA、梯度、條件分配的抽樣 -------------------------------

#' Add a group move to a Gibbs setup
#'
#' Shifts or rescales several variables together, as the built-in group moves
#' do (`moves = TRUE` in [cond_gibbs()]), but with the direction you give. The
#' move must leave the likelihood unchanged: this is checked numerically, and
#' the setup is refused if it does not. The size of the move is then drawn from
#' the priors along that direction.
#'
#' @param object A `jaba_cond_setup` from [cond_setup()] with method `"gibbs"`.
#' @param ... Named multipliers, one per variable. For a shift, `theta = 1,
#'   b = 1` adds the same number to every element of `theta` and `b`. The
#'   multiplier can also be the name of a variable that does not move:
#'   `theta = 1, d = "-a"` adds `delta` to `theta` and `-a * delta` to `d`.
#'   For `.type = "scale"` the numbers are powers: `theta = 1, a = -1`
#'   multiplies `theta` and divides `a` by the same positive number.
#' @param .type `"shift"` or `"scale"`.
#' @return The setup with one more step, which runs last in the sweep. It is
#'   also run with `moves = FALSE`.
#' @examples
#' \dontrun{
#' # y ~ bernoulli(logit = a[item] * (theta[person] - b[item]))
#' s <- cond_setup(cm, "gibbs", moves = FALSE)
#' s <- add_move(s, theta = 1, b = 1)
#' fit <- cond_fit(s)
#' }
#' @export
add_move <- function(object, ..., .type = c("shift", "scale")) {
  check_setup(object)
  type <- match.arg(.type)
  if (object$method != "gibbs") stop("jaba: add_move() is for Gibbs; use cond_setup(cm, \"gibbs\")", call. = FALSE)
  cm <- object$cm
  plan <- object$plan
  by <- list(...)
  if (length(by) == 0 || is.null(names(by)) || any(names(by) == "") || anyDuplicated(names(by))) {
    stop("jaba: add_move() needs one named multiplier per variable, like add_move(setup, theta = 1, b = 1)", call. = FALSE)
  }
  check_block_names(names(by), names(plan), "add_move()")
  for (v in names(by)) check_movable(cm, plan[[v]], type)
  coef <- lapply(names(by), \(v) move_multiplier(cm, by[[v]], v, names(by), type))
  names(coef) <- names(by)
  number <- names(by)[vapply(coef, is.numeric, logical(1))]
  if (length(number) == 0) stop("jaba: at least one multiplier in add_move() must be a number", call. = FALSE)
  # 元素最多的當主角，它的倍數化成 1
  t <- number[which.max(vapply(plan[number], `[[`, numeric(1), "n_elem"))]
  lead <- coef[[t]]
  coef <- lapply(coef[setdiff(names(coef), t)], \(k) {
    if (is.numeric(k)) return(k / lead)
    k$sign <- k$sign / lead
    k
  })
  move <- list(type = type, t = t, by = NULL, sizes = keep_seed(trial_sizes(cm, plan)), coef = coef)
  moved <- names(by)
  move$priors <- vapply(plan[moved], `[[`, integer(1), "prior_decl")
  children <- unlist(lapply(plan[moved], \(b) vapply(c(b$children, b$mvn_children), `[[`, integer(1), "decl")))
  # 動到的變數自己的先驗在目標裡，不必不變
  move$decls <- setdiff(sort(unique(children)), move$priors)
  move$n_scaled <- if (type == "scale") plan[[t]]$n_elem + sum(vapply(names(coef), \(v) coef[[v]] * plan[[v]]$n_elem, numeric(1))) else 0
  bad <- keep_seed(Filter(\(k) {
    one <- move
    one$decls <- k
    !likely_invariant(cm, one)
  }, move$decls))
  if (length(bad) > 0) {
    stop(sprintf("jaba: this move changes the likelihood of `%s`. add_move() needs multipliers that leave every linear predictor the same",
      cm$ir$decls[[bad[1]]]$target), call. = FALSE)
  }
  move <- with_likelihood(cm, plan, move)
  move$quadratic <- keep_seed(is_quadratic(cm, plan, move))
  move$size <- move_size(cm, plan, move)
  name <- move_label(by, type)
  object$custom[[name]] <- list(name = name, replaces = character(), about = NULL, vars = moved, move = move)
  object
}

check_movable <- function(cm, b, type) {
  fail <- function(msg) stop(sprintf("jaba: add_move() cannot move `%s`: %s", b$var, msg), call. = FALSE)
  if (!b$update %in% c("mh", "normal", "mvnormal", "gamma", "invgamma", "lasso")) fail(sprintf("it is a %s block", b$update))
  if (!is.null(b$cut)) fail("it has a cut in cond_plan()")
  if (!all(b$free %||% TRUE)) fail("some of its elements are fixed with fix()")
  if (type == "shift" && !all(is.infinite(b$support))) fail("its range has a limit; a shift needs a variable without limits")
  if (type == "scale" && !all(is.infinite(b$support)) && !(b$support[1] == 0 && is.infinite(b$support[2]))) {
    fail("its range is not (0, Inf) or unlimited, as a change of scale needs")
  }
}

# 倍數：數字，或不動的變數的名稱（前面可以有負號）
move_multiplier <- function(cm, k, v, moved, type) {
  if (is.numeric(k) && length(k) == 1 && is.finite(k) && k != 0) return(k)
  if (type == "shift" && is.character(k) && length(k) == 1) {
    w <- sub("^-", "", k)
    if (w %in% moved) stop(sprintf("jaba: in add_move(), the multiplier `%s` of `%s` moves too", w, v), call. = FALSE)
    x <- cm$values[[w]]
    n <- length(cm$values[[v]])
    if (!is.null(x) && (length(x) %in% c(1, n) || identical(length(x), dim(cm$values[[v]])[1]))) return(list(var = w, sign = if (startsWith(k, "-")) -1 else 1))
    stop(sprintf("jaba: in add_move(), `%s` is not a variable with one value, or with one value per element of `%s`", w, v), call. = FALSE)
  }
  stop(sprintf("jaba: in add_move(), the multiplier of `%s` must be a number other than 0%s", v,
    if (type == "shift") ", or the name of a variable" else ""), call. = FALSE)
}

move_label <- function(by, type) {
  if (type == "scale") return(sprintf("(scale %s)", paste(sprintf("%s^%s", names(by), vapply(by, format, "")), collapse = ", ")))
  k <- vapply(by, \(x) if (identical(as.numeric(suppressWarnings(as.numeric(x))), 1)) "" else paste0(format(x), " * "), "")
  sprintf("(move %s)", paste0(k, names(by), collapse = " + "))
}

own_move_step <- function(cm, plan, s) {
  list(name = s$name, update = "move", vars = s$vars, run = function(state) {
    state$values <- move_draw(cm, plan, s$move, state$values)
    state
  })
}

# ---- MALA -----------------------------------------------------------------------------

#' A gradient-based Metropolis step
#'
#' `cond_step_mala()` makes a step for [set_step()]: the Metropolis-adjusted
#' Langevin algorithm on the unconstrained scale (log or logit of a bounded
#' variable). Each element is divided by its conditional standard deviation,
#' which comes from the curvature during burn-in, so the unit of the data does
#' not matter. The proposal is `u + step^2 / 2 * g(u) + step * z` with `g` the
#' gradient of the log conditional, and it is accepted with the
#' Metropolis-Hastings probability. During burn-in the step size is tuned
#' toward an acceptance rate of 0.574 (Roberts & Rosenthal, 1998); after it, it
#' is fixed.
#'
#' `cond_gradient()` is the gradient of [cond_log_conditional()] with respect to
#' every element of a block, on the scale of the model, by central differences.
#'
#' @param vars Names of the blocks. Blocks with the same units (`a` and `b` of
#'   an item) are proposed together, one unit at a time.
#' @param step The first step size.
#' @param joint `TRUE` proposes all elements of all `vars` as one vector, with
#'   one step size and one acceptance.
#' @return `cond_step_mala()`: a function of `ctx`. The step sizes are kept in
#'   `ctx$memory`, and the acceptance rate is in `fit$accept` under the name of
#'   the step.
#' @references Roberts, G. O., & Rosenthal, J. S. (1998). Optimal scaling of
#'   discrete approximations to Langevin diffusions. *Journal of the Royal
#'   Statistical Society: Series B, 60*(1), 255-268.
#' @examples
#' \dontrun{
#' s <- cond_setup(cm, "gibbs")
#' s <- set_step(s, "items", cond_step_mala(c("a", "b")), replaces = c("a", "b"))
#' cond_geweke(s)
#' }
#' @export
cond_step_mala <- function(vars, step = 0.5, joint = FALSE) {
  if (!is.character(vars) || length(vars) == 0) stop("jaba: `vars` must be names of blocks", call. = FALSE)
  if (!is.numeric(step) || length(step) != 1 || !is.finite(step) || step <= 0) stop("jaba: `step` must be one positive number", call. = FALSE)
  force(joint)
  key <- paste0("mala: ", paste(vars, collapse = " + "))
  # 分組只看模型與計畫，同一個設定裡算一次
  cache <- new.env(parent = emptyenv())
  function(ctx) {
    if (!identical(cache$plan, ctx$plan)) {
      cache$groups <- mala_groups(ctx$cm, ctx$plan, vars)
      cache$plan <- ctx$plan
    }
    groups <- cache$groups
    m <- ctx$memory[[key]] %||% list(step = lapply(groups, \(g) rep(step, if (joint) 1 else g$n_unit)), n = 0, tuned = 0)
    if (isTRUE(ctx$burn)) {
      m$n <- m$n + 1
      m$tuned <- m$tuned + 1
    }
    # 座標的單位（條件標準差）：開始時算一次，燒入期前半每 20 次看一次，變了兩倍以上才換
    if (is.null(m$size) || isTRUE(ctx$burn) && m$n %% 20 == 0 && m$n <= (ctx$n_burn %||% 0) / 2) {
      for (i in seq_along(groups)) {
        old <- if (length(m$size) >= i) m$size[[i]]
        new <- mala_size(ctx$cm, groups[[i]], ctx$values, old)
        if (!is.null(old) && all(abs(log(new / old)) <= log(2))) next
        m$size[[i]] <- new
        m$step[[if (joint) 1 else i]][] <- step
        m$tuned <- 1
      }
    }
    for (i in seq_along(groups)) groups[[i]]$tab$size <- m$size[[i]]
    ok <- numeric()
    if (joint) {
      r <- mala_joint(ctx$cm, groups, ctx$values, m$step[[1]])
      ctx$values <- r$values
      if (isTRUE(ctx$burn)) m$step[[1]] <- mala_adapt(m$step[[1]], r$accept, m$tuned)
      ok <- r$accept
    } else {
      for (i in seq_along(groups)) {
        r <- mala_units(ctx$cm, groups[[i]], ctx$values, m$step[[i]])
        ctx$values <- r$values
        if (isTRUE(ctx$burn)) m$step[[i]] <- mala_adapt(m$step[[i]], r$accept, m$tuned)
        ok <- c(ok, r$accept)
      }
    }
    ctx$accept <- c(sum(ok), length(ok))
    ctx$memory[[key]] <- m
  }
}

# Robbins-Monro：接受率的目標是 0.574
mala_adapt <- function(step, accept, n) exp(log(step) + n^(-0.6) * (accept - 0.574))

mala_groups <- function(cm, plan, vars) {
  check_block_names(vars, names(plan), "vars")
  blocks <- lapply(vars, \(v) {
    b <- plan[[v]]
    why <- if (!b$update %in% step_kinds) sprintf("it is a %s block", b$update) else
      if (length(b$mvn_children) > 0) "it is read by the mean of a multi_normal()" else
      if (length(b$children) == 0) "no row of data reads it" else
      if (any(vapply(b$children, \(ch) isTRUE(ch$dynamic), logical(1)))) "its rows depend on a discrete variable"
    if (!is.null(why)) stop(sprintf("jaba: cond_step_mala() is not available for `%s`: %s", v, why), call. = FALSE)
    b$update <- "mh"
    b
  })
  names(blocks) <- vars
  mh_groups(cm, blocks, max_d = Inf)
}

# 組裡每個座標在無界尺度上的條件標準差。所有座標用同一個步長，所以對數尺度的座標也要換算。
# 有範圍的最多是 1：沒有資料的時候對數尺度的曲率接近 0
mala_size <- function(cm, g, values, old = NULL) {
  g$tab$size <- NULL
  u <- group_free(g, values)
  f <- \(u) suppressWarnings(group_logtarget(cm, g, values, u))
  f0 <- f(u)
  second <- function(t) {
    d <- rep(NaN, length(u))
    for (k in seq_len(g$D)) {
      on <- g$tab$pos == k & t > 0
      if (any(on)) d[on] <- (2 * f0 - f(u + t * on) - f(u - t * on))[g$tab$unit[on]]
    }
    list(d = d, noise = 100 * .Machine$double.eps * (1 + abs(f0[g$tab$unit])))
  }
  old <- old %||% rep(1, length(u))
  s <- curve_size(second, old * 0.1)
  s <- ifelse(is.finite(s), s, old)
  # 沒有範圍的看自己的條件密度：組裡其他變數的先驗很大時，和的捨入誤差會蓋過曲率
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i
    own <- if (is_linear(g$blocks[[i]])) elem_size(cm, g$blocks[[i]], values)[g$tab$elem[r]]
    s[r] <- if (is.null(own)) pmin(s[r], 1) else ifelse(is.finite(own), own, s[r])
  }
  s
}

# 每個單位各自接受。步長每個單位一個
mala_units <- function(cm, g, values, step) {
  at <- cbind(g$tab$unit, g$tab$pos)
  eps <- step[g$tab$unit]
  u <- group_free(g, values)
  cur <- group_gradient(cm, g, values, u)
  center <- u + eps^2 / 2 * cur$G[at]
  u_new <- center + eps * stats::rnorm(length(u))
  new <- group_gradient(cm, g, values, u_new)
  back <- u_new + eps^2 / 2 * new$G[at]
  log_q <- \(x, m) -sum_by((x - m)^2 / (2 * eps^2), g$tab$unit, g$n_unit)
  log_ratio <- new$f - cur$f + log_q(u, back) - log_q(u_new, center)
  accept <- log(stats::runif(g$n_unit)) < log_ratio & group_inside(g, group_set(g, values, u_new))
  accept[is.na(accept)] <- FALSE
  list(values = group_set_some(g, values, u_new, accept[g$tab$unit]), accept = accept)
}

# 所有元素一起接受。每一組的梯度是聯合密度的偏微分
mala_joint <- function(cm, groups, values, step) {
  n <- vapply(groups, \(g) nrow(g$tab), numeric(1))
  part <- rep(seq_along(groups), n)
  put <- function(u) {
    out <- values
    for (i in seq_along(groups)) out <- group_set(groups[[i]], out, u[part == i])
    out
  }
  at <- function(u) {
    vals <- put(u)
    f <- full_logjoint(cm, vals)
    G <- numeric(length(u))
    for (i in seq_along(groups)) {
      g <- groups[[i]]
      ui <- u[part == i]
      G[part == i] <- group_gradient(cm, g, vals, ui)$G[cbind(g$tab$unit, g$tab$pos)]
      raw <- group_raw(g, ui)
      for (j in seq_along(g$vars)) f <- f + sum(log_jacobian(raw[g$tab$var == j], g$blocks[[j]]$support))
    }
    list(f = f, G = G, values = vals)
  }
  u <- unlist(lapply(groups, group_free, values = values))
  cur <- at(u)
  center <- u + step^2 / 2 * cur$G
  u_new <- center + step * stats::rnorm(length(u))
  new <- at(u_new)
  log_ratio <- new$f - cur$f + (sum((u_new - center)^2) - sum((u - u_new - step^2 / 2 * new$G)^2)) / (2 * step^2)
  accept <- log(stats::runif(1)) < log_ratio && all(vapply(groups, \(g) all(group_inside(g, new$values)), logical(1)))
  accept <- isTRUE(accept)
  list(values = if (accept) new$values else values, accept = accept)
}

# 換回原尺度後仍然在開區間裡（捨入會讓很大的 u 落在邊界上）
group_inside <- function(g, values) {
  ok <- rep(TRUE, g$n_unit)
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i
    bad <- !in_open_support(values[[g$vars[i]]][g$tab$elem[r]], g$blocks[[i]]$support)
    ok[g$tab$unit[r][bad]] <- FALSE
  }
  ok
}

# 有對數條件密度可以算的區塊
step_kinds <- c("mh", "normal", "lasso", "gamma", "invgamma", "beta", "coef", "scale", "curve")

#' @rdname cond_step_mala
#' @param ctx The context passed to a step.
#' @param var Name of a block.
#' @return `cond_gradient()`: a numeric vector, one number per element.
#' @export
cond_gradient <- function(ctx, var) {
  invisible(cond_log_conditional(ctx, var))
  b <- ctx$plan[[var]]
  x <- as.vector(ctx$values[[var]])
  n <- length(x)
  unit <- b$unit %||% seq_len(n)
  pos <- b$pos %||% rep(1L, n)
  # 步長是條件標準差的 1e-5 倍以上、1e-3 倍以下，和資料的單位無關
  size <- tryCatch(suppressWarnings(elem_size(ctx$cm, b, ctx$values, pmax(abs(x), 1), target = \(cm, b, values) cond_log_conditional(ctx, var, values))),
    error = function(e) rep(NA_real_, n))
  h <- 1e-5 * pmax(1, abs(x))
  h <- ifelse(is.finite(size), pmin(pmax(h, 1e-5 * size), 1e-3 * size), h)
  # 靠近範圍的邊界時步長縮小，兩邊都要在範圍裡
  h <- pmin(h, (x - b$support[1]) / 2, (b$support[2] - x) / 2)
  out <- numeric(n)
  for (p in unique(pos)) {
    on <- pos == p
    at <- function(s) {
      values <- ctx$values
      values[[var]][] <- x + s * h * on
      cond_log_conditional(ctx, var, values)
    }
    d <- at(1) - at(-1)
    out[on] <- d[unit[on]] / (2 * h[on])
  }
  out
}

# ---- 條件分配的抽樣 ------------------------------------------------------------------------

#' Draws from common full conditionals
#'
#' The samplers the built-in Gibbs steps use, for your own steps
#' ([set_step()], [add_step()]).
#'
#' * `cond_draw_normal(prec, num)`: `N(num / prec, 1 / prec)` for every element.
#'   `prec` is the sum of the precisions, `num` the sum of precision times value.
#' * `cond_draw_mvn(prec, num)`: one vector from `N(Q^-1 h, Q^-1)`, `Q = prec` a
#'   matrix, `h = num` a vector. With `lower` and `upper` the vector is limited
#'   to that box: whole vectors are drawn until one is inside, at most 50 times.
#'   After that the elements are drawn one after another, starting from the
#'   current value `x`, which leaves the distribution unchanged in a Gibbs step.
#'   Without `x` the function stops.
#' * `cond_draw_invgamma(shape, scale)`: density proportional to
#'   `x^(-shape - 1) exp(-scale / x)`.
#' * `cond_draw_invwishart(df, scale)`: one matrix.
#' * `cond_draw_mean_mvn(X, Sigma, mean0, cov0)`: the mean of a multivariate normal.
#'   The rows of `X` are from `N(m, Sigma)` and `m` has the prior `N(mean0, cov0)`.
#' * `cond_draw_cor(x1, x2, cor)`: the correlation of two standard normal variables, with
#'   a uniform prior on (-1, 1). `steps` random walk steps on the scale of `atanh()`,
#'   starting from the current value `cor`.
#' * `cond_draw_items(y, theta, a, b, mean, prec_items)`: slope and difficulty of every
#'   item together, `a[item] * (theta[person] - b[item])` with a logit or probit link. One
#'   Metropolis-Hastings step per item, with a proposal from the gradient and
#'   the Fisher information. `y` is a matrix of 0 and 1, persons in the rows, `NA` where there is
#'   no response. The prior of `(a, b)` is normal with mean `mean` and precision matrix
#'   `prec_items`; with `lower = 0` it is cut off at `a > 0`.
#' * `cond_draw_probit(y, eta)`: the normal variable behind a probit row,
#'   `N(eta, 1)`, positive for `y = 1` and negative for `y = 0`.
#' * `cond_draw_ald(r, sigma, tau)`: the exponential mixing variable `v` of an
#'   asymmetric Laplace row with residual `r`. Given `v` the residual is normal
#'   with mean `(1 - 2 tau) / (tau (1 - tau)) v` and variance
#'   `2 sigma v / (tau (1 - tau))` (Kozumi & Kobayashi, 2011).
#'
#' See also [cond_draw_pg()] and [cond_draw_tnorm()].
#'
#' @param prec,num Precision and precision times mean.
#' @param lower,upper Limits, one number or one per element.
#' @param x The current value (only for `lower` and `upper`).
#' @param shape,scale,df Parameters of the distribution.
#' @param y,eta Response (0 or 1) and linear predictor.
#' @param r,sigma,tau Residual, scale and quantile level.
#' @param X A matrix, one row per unit.
#' @param Sigma The covariance matrix of a row of `X`.
#' @param mean0,cov0 Mean and covariance matrix of the prior of the mean.
#' @param x1,x2,cor Two vectors and the current correlation.
#' @param steps,step Number and standard deviation of the random walk steps. By default the
#'   standard deviation goes with the length of `x1`.
#' @param theta,a,b Abilities, and the current slopes and difficulties.
#' @param mean,prec_items Prior mean of `(a, b)`, two numbers or a matrix with one row per
#'   item, and the 2 x 2 prior precision matrix.
#' @param link `"logit"` or `"probit"`.
#' @return A numeric vector; a matrix for `cond_draw_invwishart()`. `cond_draw_items()`
#'   returns a list with `a`, `b` and `accept`, the numbers of accepted and proposed
#'   items, ready for `ctx$accept`. `cond_draw_cor()` has the share of accepted steps in the
#'   attribute `"accepted"`.
#' @references Kozumi, H., & Kobayashi, G. (2011). Gibbs sampling methods for
#'   Bayesian quantile regression. *Journal of Statistical Computation and
#'   Simulation, 81*(11), 1565-1578.
#' @examples
#' set.seed(1)
#' cond_draw_normal(prec = c(1, 4), num = c(0, 8))
#' cond_draw_mvn(diag(2) * 4, c(1, 2), lower = 0)
#' @name cond_draw
NULL

draw_args <- function(fun, ..., positive = character()) {
  a <- list(...)
  n <- max(lengths(a))
  for (v in names(a)) {
    if (!is.numeric(a[[v]]) || !all(is.finite(a[[v]]))) stop(sprintf("jaba: %s() needs finite numbers in `%s`", fun, v), call. = FALSE)
    if (v %in% positive && any(a[[v]] <= 0)) stop(sprintf("jaba: %s() needs positive numbers in `%s`", fun, v), call. = FALSE)
    if (!length(a[[v]]) %in% c(1, n)) {
      stop(sprintf("jaba: in %s(), `%s` has %d values and another argument has %d", fun, v, length(a[[v]]), n), call. = FALSE)
    }
    a[[v]] <- rep_len(as.numeric(a[[v]]), n)
  }
  a
}

#' @rdname cond_draw
#' @export
cond_draw_normal <- function(prec, num) {
  a <- draw_args("cond_draw_normal", prec = prec, num = num, positive = "prec")
  as.vector(.draw_gauss(a$prec, a$num))
}

#' @rdname cond_draw
#' @export
cond_draw_mvn <- function(prec, num, lower = -Inf, upper = Inf, x = NULL) {
  prec <- as.matrix(prec)
  d <- length(num)
  if (!is.numeric(prec) || !identical(dim(prec), c(d, d)) || !all(is.finite(prec)) || !all(is.finite(num))) {
    stop(sprintf("jaba: cond_draw_mvn() needs a finite %d x %d matrix in `prec` for the %d numbers in `num`", d, d, d), call. = FALSE)
  }
  lower <- rep_len(as.numeric(lower), d)
  upper <- rep_len(as.numeric(upper), d)
  if (anyNA(lower) || anyNA(upper) || any(lower >= upper)) stop("jaba: in cond_draw_mvn(), `lower` must be below `upper`", call. = FALSE)
  if (inherits(try(chol(prec), silent = TRUE), "try-error")) stop("jaba: `prec` in cond_draw_mvn() is not positive definite", call. = FALSE)
  if (!is.null(x) && (length(x) != d || !all(x >= lower & x <= upper))) {
    stop("jaba: `x` in cond_draw_mvn() must have one value per element, inside the limits", call. = FALSE)
  }
  out <- draw_mvn_box(prec, as.numeric(num), lower, upper, x)
  if (is.null(out)) {
    stop("jaba: 50 draws of cond_draw_mvn() were outside `lower` and `upper`. Give the current value in `x`", call. = FALSE)
  }
  out
}

#' @rdname cond_draw
#' @export
cond_draw_invgamma <- function(shape, scale) {
  a <- draw_args("cond_draw_invgamma", shape = shape, scale = scale, positive = c("shape", "scale"))
  1 / stats::rgamma(length(a$shape), a$shape, rate = a$scale)
}

#' @rdname cond_draw
#' @export
cond_draw_invwishart <- function(df, scale) {
  scale <- as.matrix(scale)
  if (!isSymmetric(unname(scale)) || inherits(try(chol(scale), silent = TRUE), "try-error")) {
    stop("jaba: `scale` in cond_draw_invwishart() must be a symmetric positive definite matrix", call. = FALSE)
  }
  if (!is.numeric(df) || length(df) != 1 || !is.finite(df) || df <= nrow(scale) - 1) {
    stop(sprintf("jaba: `df` in cond_draw_invwishart() must be one number above %d", nrow(scale) - 1L), call. = FALSE)
  }
  rinvwish(df, scale)
}

#' @rdname cond_draw
#' @export
cond_draw_probit <- function(y, eta) {
  a <- draw_args("cond_draw_probit", y = y, eta = eta)
  if (!all(a$y %in% c(0, 1))) stop("jaba: `y` in cond_draw_probit() must be 0 or 1", call. = FALSE)
  as.vector(.draw_probit_z(a$y, a$eta))
}

#' @rdname cond_draw
#' @export
cond_draw_ald <- function(r, sigma, tau) {
  a <- draw_args("cond_draw_ald", r = r, sigma = sigma, tau = tau, positive = "sigma")
  if (any(a$tau <= 0 | a$tau >= 1)) stop("jaba: `tau` in cond_draw_ald() must be between 0 and 1", call. = FALSE)
  ald_draw_v(a$r, list(sigma = a$sigma, shift = (1 - 2 * a$tau) / (a$tau * (1 - a$tau)), k2 = 2 / (a$tau * (1 - a$tau))))
}

#' @rdname cond_draw
#' @export
cond_draw_mean_mvn <- function(X, Sigma, mean0 = rep(0, ncol(X)), cov0) {
  X <- as.matrix(X)
  d <- ncol(X)
  inverse <- function(S, name) {
    R <- tryCatch(chol(as.matrix(S)), error = \(e) NULL)
    if (is.null(R) || ncol(R) != d) {
      stop(sprintf("jaba: `%s` in cond_draw_mean_mvn() must be a positive definite %d x %d matrix", name, d, d), call. = FALSE)
    }
    chol2inv(R)
  }
  if (length(mean0) != d) stop(sprintf("jaba: `mean0` in cond_draw_mean_mvn() must have %d values", d), call. = FALSE)
  P <- inverse(Sigma, "Sigma")
  P0 <- inverse(cov0, "cov0")
  cond_draw_mvn(nrow(X) * P + P0, drop(P %*% colSums(X) + P0 %*% mean0))
}

#' @rdname cond_draw
#' @export
cond_draw_cor <- function(x1, x2, cor, steps = 5, step = NULL) {
  n <- length(x1)
  if (length(x2) != n || length(cor) != 1 || !isTRUE(abs(cor) < 1)) {
    stop("jaba: cond_draw_cor() needs two vectors of the same length and a current value between -1 and 1", call. = FALSE)
  }
  ss <- sum(x1^2) + sum(x2^2)
  s12 <- sum(x1 * x2)
  # 最後一項是 tanh 的 Jacobian
  lp <- \(r) (1 - n / 2) * log1p(-r^2) - (ss - 2 * r * s12) / (2 * (1 - r^2))
  step <- step %||% (2.4 / sqrt(n + 1))
  z <- atanh(cor)
  taken <- 0
  for (k in seq_len(steps)) {
    new <- z + step * stats::rnorm(1)
    if (log(stats::runif(1)) < lp(tanh(new)) - lp(tanh(z))) {
      z <- new
      taken <- taken + 1
    }
  }
  structure(tanh(z), accepted = taken / steps)
}

#' @rdname cond_draw
#' @export
cond_draw_items <- function(y, theta, a, b, mean = c(1, 0), prec_items = diag(c(1, 1 / 9)), link = c("logit", "probit"), lower = -Inf) {
  link <- match.arg(link)
  y <- as.matrix(y)
  J <- ncol(y)
  if (length(theta) != nrow(y) || length(a) != J || length(b) != J) {
    stop(sprintf("jaba: cond_draw_items() needs %d values in `theta` and %d in `a` and `b`", nrow(y), J), call. = FALSE)
  }
  seen <- !is.na(y)
  y[!seen] <- 0
  if (!all(y %in% 0:1)) stop("jaba: `y` in cond_draw_items() must be 0, 1 or NA", call. = FALSE)
  P <- as.matrix(prec_items)
  if (!identical(dim(P), c(2L, 2L)) || inherits(try(chol(P), silent = TRUE), "try-error")) {
    stop("jaba: `prec_items` in cond_draw_items() must be a positive definite 2 x 2 matrix", call. = FALSE)
  }
  m <- if (is.matrix(mean)) mean else matrix(mean, J, 2, byrow = TRUE)
  # 每題的對數密度、提議的平均與精確度（Fisher 資訊）
  at <- function(a, b) {
    eta <- outer(theta, a) - rep(a * b, each = length(theta))
    if (link == "logit") {
      p <- stats::plogis(eta)
      ll <- y * eta - log1pexp(eta)
      score <- y - p
      w <- p * (1 - p)
    } else {
      s <- 2 * y - 1
      ll <- stats::pnorm(s * eta, log.p = TRUE)
      score <- s * exp(stats::dnorm(eta, log = TRUE) - ll)
      w <- exp(2 * stats::dnorm(eta, log = TRUE) - stats::pnorm(eta, log.p = TRUE) - stats::pnorm(-eta, log.p = TRUE))
    }
    score <- score * seen
    w <- w * seen
    da <- outer(theta, b, "-")
    d1 <- a - m[, 1]
    d2 <- b - m[, 2]
    g1 <- colSums(score * da) - P[1, 1] * d1 - P[1, 2] * d2
    g2 <- -a * colSums(score) - P[1, 2] * d1 - P[2, 2] * d2
    G11 <- colSums(w * da^2) + P[1, 1]
    G12 <- -a * colSums(w * da) + P[1, 2]
    G22 <- a^2 * colSums(w) + P[2, 2]
    det <- G11 * G22 - G12^2
    list(f = colSums(ll * seen) - (P[1, 1] * d1^2 + 2 * P[1, 2] * d1 * d2 + P[2, 2] * d2^2) / 2, G11 = G11, G12 = G12, G22 = G22, det = det,
      m1 = a + (G22 * g1 - G12 * g2) / det, m2 = b + (G11 * g2 - G12 * g1) / det)
  }
  logq <- function(a, b, s) {
    d1 <- a - s$m1
    d2 <- b - s$m2
    log(s$det) / 2 - (s$G11 * d1^2 + 2 * s$G12 * d1 * d2 + s$G22 * d2^2) / 2
  }
  now <- at(a, b)
  z2 <- stats::rnorm(J) / sqrt(now$det / now$G11)
  new_b <- now$m2 + z2
  new_a <- now$m1 + stats::rnorm(J) / sqrt(now$G11) - now$G12 / now$G11 * z2
  new <- at(new_a, new_b)
  ratio <- suppressWarnings(new$f - now$f + logq(a, b, new) - logq(new_a, new_b, now))
  ok <- log(stats::runif(J)) < ratio & new_a > lower
  ok <- ok & !is.na(ok)
  a[ok] <- new_a[ok]
  b[ok] <- new_b[ok]
  list(a = a, b = b, accept = c(sum(ok), J))
}

log1pexp <- function(x) ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))
