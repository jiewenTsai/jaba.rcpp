# 通用檢查：任何規劃出來的模型都能跑，不用為每個模型手寫 ----------------------------

#' Constant-difference check of the exact blocks
#'
#' `"beta"` and `"dirichlet"` blocks are checked against the prior plus the
#' children's log likelihoods in the same way. A `"discrete"` block's planned
#' log conditional is compared, level by level, with the full joint log density
#' of the model. A `"lasso"` block is checked given a random mixing variance
#' `tau2`: its normal conditional against the augmented target with the
#' Laplace prior replaced by `N(mu, tau2)`.
#'
#' A `"gamma"` block is checked the same way: its planned gamma log density
#' minus the log full conditional computed from the declarations (prior plus
#' every child's normal log density) must be constant.
#'
#' A `"curve"` block is checked at random values of the SD and the vector
#' together: the planned log density of the SD (vector integrated out) plus the
#' normal log density of the vector, against the full joint log density.
#'
#' For each `"normal"` block, draws the augmentation variables at the current
#' values, then evaluates at random points both the planned normal density
#' `log q(x)` and the augmented log full conditional computed directly from
#' the declarations (prior plus `kappa * eta - omega * eta^2 / 2` for logit,
#' `-(z - eta)^2 / 2` for probit, the normal log density for normal children).
#' Their difference must be the same at every point. The returned spread is
#' the largest range of that difference over the elements.
#'
#' Steps for several blocks are checked in the same way: an item step, whose
#' target has the augmentation variables integrated out, against the change of the
#' full log density, and a joint or marginalized draw, `log q(x) + log q(z | x)`,
#' against the augmented log density. For a block with a `cut` in [cond_plan()]
#' the density is the one without the declaration that is cut.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param values Values to check at (default: the starting values with every
#'   continuous variable perturbed, so that no child is degenerate).
#' @param n_points Number of random points.
#' @return A named vector of spreads, one per block and one per step for several blocks (about 1e-12 when correct).
#' @export
cond_check_conditionals <- function(cm, plan = cond_plan(cm), values = NULL, n_points = 6) {
  # 預設在擾動後且符合次序／固定限制的值上檢查，直接與全模型的（擴充）對數聯合密度比對，不重用 b$children
  values <- values %||% sorted_jitter(cm)
  plan <- gibbs_plan(plan, "newton")
  aug <- augment(cm, plan, values)
  aug_decls <- augmented_decls(plan)
  checked <- Filter(\(b) b$update %in% c("normal", "gamma", "invgamma", "beta", "dirichlet", "mvnormal",
    "invwishart", "wishart", "discrete_joint", "discrete", "lasso", "mh", "cml", "coef", "scale", "curve"), plan)
  one <- function(b) {
    if (b$update == "coef") return(coef_spread(cm, b, values, aug, aug_decls, n_points))
    if (b$update == "scale") return(scale_spread(cm, b, values, n_points))
    if (b$update == "cml") return(cml_spread(cm, b, values, n_points))
    if (b$update == "curve") return(curve_spread(cm, b, values, aug, aug_decls, n_points))
    if (b$update == "discrete") return(discrete_spread(cm, b, values))
    if (b$update == "lasso") return(lasso_spread(cm, b, plan, values, aug, aug_decls, n_points))
    if (b$update == "discrete_joint") return(discrete_joint_spread(cm, b, values))
    if (b$update == "dirichlet") return(dirichlet_spread(cm, b, values, n_points))
    if (b$update == "mvnormal" && !isFALSE(b$conjugate)) return(mvn_spread(cm, b, values, aug, aug_decls, n_points))
    if (b$update == "normal" && length(b$mvn_children) > 0) return(joint_normal_spread(cm, b, values, aug, aug_decls, n_points))
    if (b$update %in% c("invwishart", "wishart")) return(mat_spread(cm, b, values, n_points))
    if (b$update == "mh" || (b$update == "mvnormal" && isFALSE(b$conjugate))) return(mh_spread(cm, b, values, n_points))
    if (b$update == "beta") {
      part <- beta_conditional(cm, b, values)
      log_q <- \(x) stats::dbeta(x, part$a, part$b, log = TRUE)
      use_aug <- FALSE
    } else if (b$update == "normal") {
      part <- normal_conditional(cm, b, values, aug)
      log_q <- \(x) stats::dnorm(x, part$num / part$prec, 1 / sqrt(part$prec), log = TRUE)
      use_aug <- TRUE
    } else {
      part <- gamma_conditional(cm, b, values)
      log_q <- \(x) gamma_logq(b, part, x)
      use_aug <- FALSE
    }
    joint_fn <- if (use_aug) \(v) full_augmented_logjoint(cm, v, aug, aug_decls, b$cut) else \(v) full_logjoint(cm, v, b$cut)
    free <- rep_len(b$free %||% TRUE, b$n_elem)
    if (!any(free)) return(0)
    x0 <- values[[b$var]]
    q0 <- log_q(x0)
    l0 <- joint_fn(values)
    max(vapply(seq_len(n_points), \(i) {
      on <- free & (if (sum(free) == 1) TRUE else stats::runif(b$n_elem) < 0.5)
      if (!any(on)) on[which(free)[1]] <- TRUE
      x <- x0
      x[on] <- random_point_block(cm, b, values)[on]
      values_x <- values
      values_x[[b$var]][] <- x
      qx <- log_q(x)
      lx <- joint_fn(values_x)
      max(abs(sum((qx - q0)[on]) - (lx - l0)), abs((qx - q0)[!on]), 0)
    }, numeric(1)))
  }
  # 有精確抽樣的區塊，隨機漫步（mh = "rw"）的目標也查
  out <- vapply(checked, \(b) max(one(b), if (!is.null(b$exact)) mh_spread(cm, b, values, n_points)), numeric(1))
  for (g in plan_groups(plan)) {
    out[[g$name]] <- if (g$kind == "item") item_spread(cm, plan, g, values, n_points) else
      group_draw_spread(cm, plan, g, values, aug, aug_decls, n_points)
  }
  out
}

# Dirichlet：計畫的 Dirichlet 對數密度減掉全模型對數聯合密度為常數
dirichlet_spread <- function(cm, b, values, n_points) {
  a <- dirichlet_conditional(cm, b, values)
  diffs <- vapply(seq_len(n_points), \(i) {
    x <- values[[b$var]]
    for (el in simplex_rows(b)) {
      g <- stats::rgamma(length(el), 1)
      x[el] <- g / sum(g)
    }
    values[[b$var]][] <- x
    log_q <- sum(ifelse(a == 1, 0, (a - 1) * log(x)))
    log_q - full_logjoint(cm, values)
  }, numeric(1))
  diff(range(diffs))
}

# 聯合常態區塊：計畫的聯合常態減掉全模型擴充對數聯合密度為常數
joint_normal_spread <- function(cm, b, values, aug, aug_decls, n_points) {
  part <- normal_conditional(cm, b, values, aug)
  mean <- solve(part$Q, part$num)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- mean + stats::rnorm(b$n_elem)
    values[[b$var]][] <- x
    r <- x - mean
    log_q <- -0.5 * sum(r * (part$Q %*% r))
    log_q - full_augmented_logjoint(cm, values, aug, aug_decls, b$cut)
  }, numeric(1))
  diff(range(diffs))
}

# 聯合離散區塊：幾個人各換遍所有剖面，計畫的對數條件密度減掉整個模型的對數聯合密度要對每個剖面都相同
discrete_joint_spread <- function(cm, b, values, n_check = 3) {
  lt <- joint_discrete_logtarget(cm, b, values)
  units <- unique(round(seq(1, b$n_units, length.out = min(n_check, b$n_units))))
  max(vapply(units, \(i) {
    d <- vapply(seq_len(nrow(b$profiles)), \(p) {
      v <- values
      v[[b$var]][b$unit_elems[i, ]] <- b$profiles[p, ]
      lt[i, p] - full_logjoint(cm, v)
    }, numeric(1))
    d <- d[is.finite(d)]
    if (length(d) < 2) 0 else diff(range(d))
  }, numeric(1)))
}

# 多變量常態區塊：所有單位的計畫密度總和減掉全模型擴充對數聯合密度為常數
mvn_spread <- function(cm, b, values, aug, aug_decls, n_points) {
  part <- mvn_conditional(cm, b, values, aug)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- matrix(stats::rnorm(b$n_units * b$dim), b$n_units)
    values[[b$var]][as.vector(b$unit_elems)] <- as.vector(x)
    log_q <- sum(vapply(seq_len(b$n_units), \(i) {
      Q <- part$Q[, , i]
      r <- x[i, ] - solve(Q, part$num[i, ])
      as.numeric(0.5 * determinant(Q)$modulus - 0.5 * crossprod(r, Q %*% r))
    }, numeric(1)))
    log_q - full_augmented_logjoint(cm, values, aug, aug_decls, b$cut)
  }, numeric(1))
  diff(range(diffs))
}

# 共變數（精確度）矩陣區塊：計畫的（逆）Wishart 減掉全模型對數聯合密度為常數
mat_spread <- function(cm, b, values, n_points) {
  part <- mat_conditional(cm, b, values)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- stats::rWishart(1, b$dim + 3, diag(b$dim))[, , 1] / (b$dim + 3)
    values[[b$var]][] <- x
    mat_logq(b, part, x) - full_logjoint(cm, values)
  }, numeric(1))
  diff(range(diffs))
}

# MH 與單位區塊（含非共軛 mvnormal 與 ordered）：部分單位移動時，區塊目標差等於全模型聯合密度差，未動單位為 0
mh_spread <- function(cm, b, values, n_points) {
  eval_b <- if (is.null(b$unit)) \(v) block_logtarget(cm, b, v) else \(v) unit_logtarget(cm, b, v)
  f0 <- eval_b(values)
  l0 <- full_logjoint(cm, values, b$cut)
  n_u <- b$n_unit %||% b$n_elem
  unit <- b$unit %||% seq_len(b$n_elem)
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  if (!any(free)) return(0)
  max(vapply(seq_len(n_points), \(i) {
    on_u <- if (n_u == 1) TRUE else stats::runif(n_u) < 0.5
    if (!any(on_u)) on_u[1] <- TRUE
    cand <- random_point_block(cm, b, values, sd = 0.05)
    vx <- values
    sel <- free & on_u[unit]
    vx[[b$var]][sel] <- cand[sel]
    if (!is.null(cm$ordered[[b$var]]) && is.null(cm$fixed[[b$var]])) {
      vx[[b$var]][] <- sort_along(vx[[b$var]], cm$ordered[[b$var]]$axis)
      vx[[b$var]][!sel] <- values[[b$var]][!sel]
    }
    f1 <- eval_b(vx)
    l1 <- full_logjoint(cm, vx, b$cut)
    if (!is.finite(l0) || !is.finite(l1)) return(if (identical(is.finite(sum(f1)), is.finite(l1))) 0 else Inf)
    max(abs(sum(f1 - f0) - (l1 - l0)), abs((f1 - f0)[!on_u]), 0)
  }, numeric(1)))
}

# CML：條件概似和原模型的概似比。給定任何能力，log p(作答 | theta) - log p(總分 | theta) 都等於條件概似，
# 總分的機率由每一列各類別的機率逐題疊加算出（不經過 delta 與初等對稱函數）。回傳兩者差值的全距
cml_spread <- function(cm, b, values, n_points) {
  cml <- cm$cml
  k <- cml$decl
  d <- cm$ir$decls[[k]]
  base <- if (d$dist == "dpcm") 1 else 0
  probe <- values
  probe[[cml$latent]][] <- seq_along(probe[[cml$latent]])
  zero <- values
  zero[[cml$latent]][] <- 0
  person <- as.integer(round(eval_decl(cm, k, cml$pred, probe) - eval_decl(cm, k, cml$pred, zero)))
  nth <- stats::ave(person, person, FUN = seq_along)
  score <- decl_target(cm, k, values) - base
  N <- length(values[[cml$latent]])
  total <- sum_by(score, person, N)
  ref <- function(v) {
    v[[cml$latent]][] <- stats::rnorm(N)
    lp <- vapply(0:cml$L, \(s) {
      vs <- v
      vs[[d$target]][] <- s + base
      decl_loglik(cm, k, vs)
    }, numeric(d$n_rows))
    lp <- matrix(lp, d$n_rows)
    P <- matrix(0, N, cml$L * max(nth) + 1)
    P[, 1] <- 1
    for (j in seq_len(max(nth))) {
      rows <- which(nth == j)
      p <- person[rows]
      new <- 0 * P[p, , drop = FALSE]
      for (s in 0:cml$L) {
        to <- seq_len(ncol(P) - s)
        new[, to + s] <- new[, to + s] + P[p, to, drop = FALSE] * exp(lp[rows, s + 1])
      }
      P[p, ] <- new
    }
    out <- sum(lp[cbind(seq_along(score), score + 1)]) - sum(log(P[cbind(seq_len(N), total + 1)]))
    for (kk in cml$other_decls) out <- out + sum(decl_loglik(cm, kk, v))
    out
  }
  diffs <- vapply(seq_len(n_points + 1), \(i) {
    v <- values
    if (i > 1) for (w in b$vars) {
      e <- which(b$free[[w]])
      v[[w]][e] <- from_free(to_free(values[[w]][e], sup_at(b$support[[w]], e)) + stats::rnorm(length(e), 0, 0.5), sup_at(b$support[[w]], e))
    }
    cml_logpost(cm, v) - ref(v)
  }, numeric(1))
  if (!all(is.finite(diffs))) return(Inf)
  diff(range(diffs))
}

random_point_block <- function(cm, b, values, sd = 0.7) {
  x <- values[[b$var]]
  k <- b$prior_decl
  lo <- rep_len(sup_side(b$support, 1), length(x))
  hi <- rep_len(sup_side(b$support, 2), length(x))
  if (!is.null(k) && isTRUE(cm$ir$decls[[k]]$truncated)) {
    bd <- decl_bounds(cm, k, values)
    e <- cm$elem_of_row[[k]]
    lo[e] <- pmax(lo[e], bd$lower)
    hi[e] <- pmin(hi[e], bd$upper)
  }
  vapply(seq_along(x), \(j) random_point(x[j], c(lo[j], hi[j]), sd = sd), numeric(1))
}

random_point <- function(x, s, sd = 0.7) {
  if (is.finite(s[1]) && is.finite(s[2])) return(from_free(to_free(x, s) + stats::rnorm(length(x), 0, sd), s))
  if (is.finite(s[1]) || is.finite(s[2])) return(from_free(to_free(x, s) + stats::rnorm(length(x), 0, sd), s))
  x + stats::rnorm(length(x), 0, sd)
}

# 全模型的擴充對數聯合密度：遍歷模型所有隨機宣告（不經過 b$children），只把擴充宣告換成擴充對數概似
# cut：cond_plan(cut = ) 拿掉的宣告
full_augmented_logjoint <- function(cm, values, aug, aug_decls, cut = NULL) {
  stoch <- setdiff(which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1))), cut)
  out <- order_total_penalty(cm, values)
  for (k in stoch) {
    if (!k %in% aug_decls) {
      out <- out + sum(decl_loglik(cm, k, values))
      next
    }
    fam <- cm$families[[k]]
    eta <- eval_decl(cm, k, fam$eta, values)
    y <- decl_target(cm, k, values)
    a <- aug[[as.character(k)]]
    term <- switch(fam$type,
      logit = {
        size <- eval_decl(cm, k, fam$size, values)
        (y - size / 2) * eta - a * eta^2 / 2
      },
      probit = -(a - eta)^2 / 2,
      ald = {
        t <- ald_terms(cm, k, values)
        stats::dnorm(y, eta + t$shift * a, sqrt(t$k2 * t$sigma * a), log = TRUE)
      }
    )
    out <- out + sum(term)
  }
  out
}

order_total_penalty <- function(cm, values) {
  out <- 0
  for (v in names(cm$ordered)) {
    out <- out + sum(order_penalty(cm, list(var = v, n_elem = length(values[[v]])), values[[v]]))
  }
  out
}

#' Geweke test of the planned sampler
#'
#' Compares the prior (forward draws) with the marginal of the
#' successive-conditional chain that alternates one [gibbs_sweep()] with a new
#' data set drawn given the parameters (Geweke, 2004). A correct sampler gives
#' the prior, so the z statistics are standard normal. Moments tested: the mean
#' and the mean square of every element (for blocks of up to `max_elem`
#' elements) or of the block average (larger blocks). An element whose prior has
#' very heavy tails (a half-t variance) has no useful mean square; the moments
#' are then those of its log, or of its inverse hyperbolic sine when it can be
#' negative.
#'
#' The test passes when every p-value, after Holm's correction, is above 0.01.
#' The chain is cut into `n_starts` parts, and each part starts from a new draw from
#' the prior. The parts are then independent, and the standard error comes from the
#' spread of their means. The p-values are right even when the chain moves
#' slowly.
#'
#' A slow chain can still miss a wrong step, because it stays close to its correct starts.
#' When `ess` (the effective sample size of the chain) is below 400, use a larger
#' `n_iter` or narrower priors. A half-t prior on a variance makes the chain
#' stay near 0 for long periods, and then a correct sampler still fails a little too often
#' (3 of 80 tests in a simulation). Test the model with an inverse gamma prior, such
#' as `inv_gamma(3, 1)`, on the variances.
#'
#' @param cm A `jaba_cond` object, or a setup from [cond_setup()] (method
#'   `"gibbs"`): then the sweep under test is the one of the setup, your own
#'   steps included, with its `mh` and `moves` settings. Or the `steps` of a
#'   [cond_sampler()], a named list of functions of `ctx`: then `prior` and `simulate`
#'   are needed.
#' @param plan A plan from [cond_plan()].
#' @param n_iter Length of the successive-conditional chain, all parts together.
#' @param n_starts Number of parts, each with its own start from the prior.
#' @param n_forward Number of forward draws.
#' @param n_warmup Sweeps used to tune the MH steps before the chain starts.
#' @param max_elem Blocks larger than this are tested through their average.
#' @param mh,moves As in [cond_gibbs()].
#' @param simulate_from Another model from [cond_model()] with the same variables.
#'   The prior draws and the data then come from it, and the sampler is still that of
#'   `cm`. When the two models differ (another prior, another link) the test must
#'   fail: a check of the check.
#' @param prior,simulate For the steps of a [cond_sampler()]: functions of `ctx`.
#'   `prior` returns a named list with all parameters, drawn from the prior;
#'   `simulate` returns a named list with new data, drawn given `ctx$values`. Both
#'   can read the constants from `ctx$data`.
#' @param data For the steps of a [cond_sampler()]: a named list with the constants
#'   that the steps, `prior` and `simulate` read.
#' @return A check (see [jaba-tables]) with one row per moment: `check`,
#'   `forward`, `chain`, `ess`, `z`, `p.value`, `p.holm` and `passed`.
#'   `attr(x, "passed")` is `TRUE` when all passed.
#' @examples
#' # the steps of your own sampler: y ~ normal(mu, 1), mu ~ normal(0, 1)
#' set.seed(1)
#' steps <- list(mu = function(ctx) {
#'   y <- ctx$data$y
#'   ctx$values$mu <- rnorm(1, sum(y) / (length(y) + 1), 1 / sqrt(length(y) + 1))
#' })
#' cond_geweke(steps, n_iter = 2000, n_forward = 2000, n_warmup = 0,
#'   prior = function(ctx) list(mu = rnorm(1)),
#'   simulate = function(ctx) list(y = rnorm(ctx$data$n, ctx$values$mu)),
#'   data = list(n = 5))
#' @export
cond_geweke <- function(cm, plan = cond_plan(cm), n_iter = 20000, n_forward = 20000,
                        n_warmup = 1000, max_elem = 10, mh = c("newton", "rw"), moves = TRUE, simulate_from = NULL, n_starts = 50,
                        prior = NULL, simulate = NULL, data = list()) {
  check_whole(n_starts, "n_starts", 5)
  if (!is.null(prior) || !is.null(simulate) || is.list(cm) && !inherits(cm, c("jaba_cond", "jaba_cond_setup")) && all(vapply(cm, is.function, TRUE))) {
    if (inherits(cm, c("jaba_cond", "jaba_cond_setup"))) {
      stop("jaba: `prior` and `simulate` are for your own steps; a model already has both. Leave them out", call. = FALSE)
    }
    return(geweke_own(cm, data, prior, simulate, n_iter, n_forward, n_warmup, max_elem, n_starts))
  }
  custom <- list()
  if (inherits(cm, "jaba_cond_setup")) {
    if (cm$method != "gibbs") stop("jaba: cond_geweke() needs a setup with method \"gibbs\"", call. = FALSE)
    if (isTRUE(cm$options$collapse)) {
      stop("jaba: cond_geweke() tests the uncollapsed Gibbs sweep; use cond_sbc() or cond_check_grid() for collapse = TRUE", call. = FALSE)
    }
    custom <- setup_steps(cm)
    plan <- cm$plan
    if (missing(mh) && !is.null(cm$options$mh)) mh <- cm$options$mh
    if (missing(moves) && !is.null(cm$options$moves)) moves <- cm$options$moves
    cm <- cm$cm
  }
  if (!inherits(cm, "jaba_cond")) {
    stop("jaba: cond_geweke() needs a model from cond_model() or a setup from cond_setup(). It simulates from the declarations", call. = FALSE)
  }
  if (length(attr(plan, "cut")) > 0) {
    stop("jaba: cond_geweke() needs draws from one joint distribution; a plan with `cut` has none. Check the plan without `cut`", call. = FALSE)
  }
  mh <- match.arg(mh)
  plan <- gibbs_plan(plan, mh)
  own <- own_blocks(plan, custom)
  est_vars <- setdiff(cm$est_vars, cm$cml$excluded)
  simulate <- geweke_simulator(cm, simulate_from)
  g <- function(values) {
    unlist(lapply(est_vars, \(v) if (length(values[[v]]) > max_elem) mean(values[[v]]) else as.vector(values[[v]])), use.names = FALSE)
  }
  labels <- unlist(lapply(est_vars, \(v) {
    n <- length(cm$values[[v]])
    if (n > max_elem) sprintf("mean(%s)", v) else elem_names(v, n, cm)
  }))
  forward <- matrix(t(replicate(n_forward, g(simulate(cm$values, "all")))), n_forward)
  if (n_iter < 10 * n_starts) stop(sprintf("jaba: `n_iter` must be at least 10 times `n_starts` (%d)", as.integer(n_starts)), call. = FALSE)
  state <- gibbs_state(cm, own, simulate(cm$values, "all"))
  state$steps <- gibbs_steps(cm, plan, custom)
  state$rescale <- keep_seed(rescale_pairs(cm, own))
  if (length(custom) > 0) {
    state$ctx <- new_ctx(cm, plan, "gibbs")
    state$ctx$n_iter <- n_iter
    state$ctx$n_burn <- n_warmup
  }
  if (moves) state <- add_moves(cm, plan, state)
  if (mh == "newton" && n_warmup >= 200) state$groups <- mh_groups(cm, own)
  for (it in seq_len(n_warmup)) {
    state$it <- it
    if (!is.null(state$ctx)) { state$ctx$iter <- it; state$ctx$burn <- TRUE }
    state <- gibbs_sweep(cm, plan, state)
    state <- link_learn(cm, newton_learn(cm, state, it, n_warmup), it, n_warmup)
    state$values <- simulate(state$values, "data")
    state <- rescale_learn(cm, plan, steps_learn(cm, plan, state, it, n_warmup), it, n_warmup)
    if (it %% 50 == 0) state <- adapt_steps(state)
  }
  chain <- matrix(NA_real_, n_iter, ncol(forward))
  part <- ceiling(seq_len(n_iter) * n_starts / n_iter)
  for (it in seq_len(n_iter)) {
    state$it <- it
    if (it == 1 || part[it] != part[it - 1]) state$values <- simulate(cm$values, "all")
    if (!is.null(state$ctx)) { state$ctx$iter <- n_warmup + it; state$ctx$burn <- FALSE }
    state <- gibbs_sweep(cm, plan, state)
    state$values <- simulate(state$values, "data")
    chain[it, ] <- g(state$values)
  }
  geweke_table(forward, chain, labels, part)
}

# 先驗與資料的抽樣。from 是另一個模型時，只拿有分配的變數，其他（資料、常數）留 cm 的
geweke_simulator <- function(cm, from) {
  if (is.null(from)) return(\(values, what) simulate_values(cm, values, if (what == "data") cm$est_vars))
  if (!inherits(from, "jaba_cond")) stop("jaba: `simulate_from` must come from cond_model()", call. = FALSE)
  shared <- c(cm$est_vars, observed_targets(cm))
  bad <- Filter(\(v) length(from$values[[v]]) != length(cm$values[[v]]), shared)
  if (length(bad) > 0 || !setequal(cm$est_vars, from$est_vars)) {
    stop(sprintf("jaba: the model in `simulate_from` must have the same variables with the same lengths as `cm`%s",
      if (length(bad) > 0) sprintf(" (look at `%s`)", bad[1]) else ""), call. = FALSE)
  }
  \(values, what) {
    v <- from$values
    v[shared] <- values[shared]
    values[shared] <- simulate_values(from, v, if (what == "data") from$est_vars)[shared]
    values
  }
}

geweke_table <- function(forward, chain, labels, part) {
  rows <- lapply(seq_along(labels), \(j) {
    f <- forward[, j]
    x <- chain[, j]
    if (stats::var(f) == 0 && stats::var(x) == 0) return(NULL)
    label <- labels[j]
    # 尾巴太厚：平均與平方的變異數沒有意義，換尺度
    if (mean((f - mean(f))^4) > 30 * stats::var(f)^2) {
      up <- all(f > 0) && all(x > 0)
      f <- if (up) log(f) else asinh(f)
      x <- if (up) log(x) else asinh(x)
      label <- sprintf(if (up) "log %s" else "asinh %s", label)
    }
    one <- function(f, x, label) {
      # 各段從先驗的新抽樣開始，互相獨立：段平均的變異就是標準誤，自由度照 Welch。z 是同樣 p 值的標準常態分位數
      m <- tapply(x, part, mean)
      v <- c(stats::var(f) / length(f), stats::var(m) / length(m))
      t <- (mean(m) - mean(f)) / sqrt(sum(v))
      z <- -sign(t) * stats::qnorm(stats::pt(-abs(t), sum(v)^2 / (v[2]^2 / (length(m) - 1)), log.p = TRUE), log.p = TRUE)
      data.frame(check = label, forward = mean(f), chain = mean(m), ess = sum(tapply(x, part, mcmc_ess)), z = z)
    }
    # 0/1 變數的平方和它自己相同
    rbind(one(f, x, sprintf("E[%s]", label)), if (!all(f %in% 0:1)) one(f^2, x^2, sprintf("E[(%s)^2]", label)))
  })
  out <- do.call(rbind, rows)
  out$p.value <- 2 * stats::pnorm(-abs(out$z))
  out$p.holm <- stats::p.adjust(out$p.value, "holm")
  out$passed <- out$p.holm > 0.01
  low <- which(out$ess < 400)
  as_cond_check(out, title = sprintf("Geweke test: %d sweeps from %d starts", length(part), max(part)), note = if (length(low) > 0) {
    sprintf("The smallest effective sample size is %.0f (%s). Below 400 a wrong step can stay unnoticed; use a larger `n_iter` or narrower priors.",
      min(out$ess), out$check[which.min(out$ess)])
  })
}

# 批次平均的 Monte Carlo 標準誤
batch_mcse <- function(x, n_batches = 50) {
  n_batches <- min(n_batches, length(x))
  if (n_batches < 2) return(NA_real_)
  size <- floor(length(x) / n_batches)
  means <- vapply(seq_len(n_batches), \(i) mean(x[(i - 1) * size + seq_len(size)]), numeric(1))
  stats::sd(means) / sqrt(n_batches)
}

# 全模型的對數聯合密度（含 ordered() 錐限制）
full_logjoint <- function(cm, values, cut = NULL) {
  stoch <- setdiff(which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1))), cut)
  order_total_penalty(cm, values) + sum(vapply(stoch, \(k) sum(decl_loglik(cm, k, values)), numeric(1)))
}

discrete_spread <- function(cm, b, values, n_check = 3) {
  lt <- matrix(discrete_logtarget(cm, b, values), nrow = b$n_elem)
  max(vapply(utils::head(sample.int(b$n_elem), n_check), \(j) {
    d <- vapply(seq_along(b$levels), \(l) {
      v <- values
      v[[b$var]][j] <- b$levels[l]
      lt[j, l] - full_logjoint(cm, v)
    }, numeric(1))
    d <- d[is.finite(d)]
    if (length(d) < 2) 0 else diff(range(d))
  }, numeric(1)))
}

# lasso：給定 tau2（隨機），條件常態對上「全模型擴充聯合密度中 Laplace 先驗換成 N(mu, tau2)」
lasso_spread <- function(cm, b, plan, values, aug, aug_decls, n_points) {
  la <- laplace_args(cm, b, values)
  tau2 <- stats::runif(b$n_elem, 0.05, 2)
  part <- normal_conditional(cm, b, values, aug, with_prior = FALSE)
  prec <- part$prec + 1 / tau2
  mean <- (part$num + la$mu / tau2) / prec
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  if (!any(free)) return(0)
  joint_lasso <- function(vx) {
    x <- vx[[b$var]]
    full_augmented_logjoint(cm, vx, aug, aug_decls, b$cut) - sum(decl_loglik(cm, b$prior_decl, vx)) +
      sum(stats::dnorm(x, la$mu, sqrt(tau2), log = TRUE))
  }
  x0 <- values[[b$var]]
  q0 <- stats::dnorm(x0, mean, 1 / sqrt(prec), log = TRUE)
  l0 <- joint_lasso(values)
  max(vapply(seq_len(n_points), \(i) {
    x <- x0
    x[free] <- random_point_block(cm, b, values)[free]
    vx <- values
    vx[[b$var]][] <- x
    qx <- stats::dnorm(x, mean, 1 / sqrt(prec), log = TRUE)
    max(abs(sum((qx - q0)[free]) - (joint_lasso(vx) - l0)), abs((qx - q0)[!free]), 0)
  }, numeric(1)))
}
