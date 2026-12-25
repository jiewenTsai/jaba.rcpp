# 變分推論（CAVI）：和 cond_gibbs()、cond_ecm() 同一個計畫，第三種用法 --------------------------
#
# Gibbs 從條件分配抽樣，ECM 取它的眾數，CAVI 把 q(x) 設成 exp E_q[log p(x | 其餘)]：
# 形式同條件分配，自然參數換成 q 下的期望。q 假設各區塊獨立。
#   常態區塊      q = N(E[num] / E[prec], 1 / E[prec])，先驗截斷時 q 也截斷
#   logit 列      omega ~ PG(size, c)，c^2 = E[eta^2]；probit 列的 z 是截斷常態
#   變異數區塊    q 是反 Gamma；half-t 先驗用 Huang 與 Wand（2013）的輔助變數
#   quadrature()  q 沒有形式的限制，放在 ECM 的適應式格點上；給定能力是常態的速度用 3 個節點就精確
# 預測式要是參數的乘積之和（multilinear），所以 E[eta] 與 E[eta^2] 只用到每個元素的平均與二階動差。

#' Variational inference
#'
#' `cond_vi()` approximates the posterior by a product of independent parts,
#' one per element of the parameters and one per person, and finds the closest
#' such product by coordinate ascent (CAVI). It uses the same model and the
#' same plan as [cond_gibbs()] and [cond_ecm()], and takes about as long as
#' ECM.
#'
#' The means are usually close to those of [cond_gibbs()]. **The standard
#' deviations are too small**, because the product leaves out the posterior
#' correlations. Use it for a first look at a model or for starting values
#' (`cond_gibbs(cm, init = fit)`), and [cond_gibbs()] for the standard
#' errors that you report.
#'
#' Each block gets the form of its full conditional:
#'
#' * a normal block gets a normal distribution, truncated when the prior is;
#' * a variance with an `inv_gamma()` or `half_t_var()` prior gets an inverse
#'   gamma distribution. So does the square of a standard deviation with a
#'   `half_t()` prior. A precision with a `gamma()` prior gets a gamma
#'   distribution;
#' * a variable marked `quadrature()` gets a distribution of any form, on the
#'   nodes of [cond_ecm()]. Several such variables of a person keep their
#'   dependence.
#'
#' Rows can be normal, Bernoulli with a logit or probit link, or binomial with a
#' logit link.
#' Every predictor must be a sum of products of parameters and data. Other
#' blocks and rows stop with a message that names them.
#'
#' @param cm A `jaba_cond` object from [cond_model()].
#' @param plan A plan from [cond_plan()].
#' @param n_nodes Number of quadrature nodes, as in [cond_ecm()]. The nodes are always
#'   adaptive; the same nodes for everybody (`adaptive = FALSE` in `cond_ecm()`) would give the same result.
#' @param tol Stop when the relative change of the lower bound is below `tol`.
#' @param max_iter Largest number of sweeps.
#' @param init Starting values, as in [cond_ecm()].
#' @return An object of class `jaba_cond_vi`, a list with
#' * `q`: for every block a list with `form` (`"normal"`, `"variance"`,
#'   `"sd"`, `"precision"`), `mean` and `sd`, and the parameters: `mu`,
#'   `sigma`, `lower`, `upper` of the normal, or `shape` and `scale` of the
#'   inverse gamma distribution of the variance;
#' * `elbo`: the lower bound of the log evidence after every sweep;
#' * `converged`, `iterations`, `values` (posterior means), `eap` and `psd`
#'   (means and standard deviations of the `quadrature()` variables), `cm` and
#'   `plan`.
#'
#' `coef()` gives the means, `vcov()` the diagonal covariance matrix, and
#' `summary()` the means, standard deviations and central intervals of `q`.
#' @references
#' Blei, D. M., Kucukelbir, A., and McAuliffe, J. D. (2017). Variational
#' inference: A review for statisticians. *Journal of the American Statistical
#' Association, 112*(518), 859-877.
#'
#' Durante, D., and Rigon, T. (2019). Conditionally conjugate mean-field
#' variational Bayes for logistic models. *Statistical Science, 34*(3),
#' 472-485.
#' @seealso [cond_check_vi()]
#' @examples
#' set.seed(1)
#' d <- list(person = rep(1:200, 5), item = rep(1:5, each = 200), N = 200, J = 5)
#' d$y <- rbinom(1000, 1, plogis(rnorm(200)[d$person] - c(-1, -0.5, 0, 0.5, 1)[d$item]))
#' m <- jaba.ir::jaba_model({
#'   a ~ normal(1, 1, dim = J, lower = 0)
#'   b ~ normal(0, 3, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
#' })
#' fit <- cond_vi(cond_model(m, d))
#' fit
#' head(cond_scores(fit))
#' @export
cond_vi <- function(cm, plan = cond_plan(cm), n_nodes = NULL, tol = 1e-10, max_iter = 1000, init = NULL) {
  if (!inherits(cm, "jaba_cond")) stop("jaba: `cm` must come from cond_model()", call. = FALSE)
  if (!is.numeric(tol) || length(tol) != 1 || !isTRUE(tol > 0)) stop("jaba: `tol` must be one positive number", call. = FALSE)
  if (!is.numeric(max_iter) || length(max_iter) != 1 || !isTRUE(max_iter >= 1)) {
    stop("jaba: `max_iter` must be one whole number, 1 or more", call. = FALSE)
  }
  say_held(cm)
  E <- keep_seed(vi_setup(cm, plan, n_nodes))
  vi_fit(E, vi_start(E, init), tol, max_iter)
}

vi_fit <- function(E, Q, tol, max_iter) {
  elbo <- numeric()
  drop <- 0
  converged <- FALSE
  last <- -Inf
  cap <- 5
  repeat {
    # 每一回合格點固定，下界不會下降；回合之間格點重新放好
    E <- vi_place(E, Q)
    here <- numeric()
    settled <- FALSE
    now <- vi_state(E, Q)
    # 每個人的分配離開節點太遠時（R/ecm.R 的 grid_stale()），下界不可信：不採用那個外插，或提早重放格點
    stale <- if (is.null(E$setup)) \(state) FALSE else grid_stale(E$setup, now$e$W)
    path <- list(Q)
    repeat {
      # 兩輪之後外插一次（SQUAREM，同 cond_ecm()），下界比較高才採用，所以下界還是不會下降
      if (length(path) == 3) {
        far <- vi_extrapolate(E, path)
        jump <- if (!is.null(far)) vi_state(E, far)
        if (!is.null(jump) && is.finite(jump$value) && jump$value > now$value && !stale(list(weights = jump$e$W))) {
          Q <- far
          now <- jump
        }
        path <- list(Q)
      }
      here <- c(here, now$value)
      moved <- stale(list(weights = now$e$W))
      if (settled || moved || length(here) >= cap || length(elbo) + length(here) >= max_iter) break
      before <- now$value
      for (v in names(Q)) Q[[v]] <- vi_update(E, Q, now$e, v)
      now <- vi_state(E, Q)
      path <- c(path, list(Q))
      size <- max(1, abs(now$value))
      drop <- min(drop, (now$value - before) / size)
      settled <- abs(now$value - before) < tol * size
    }
    value <- now$value
    elbo <- c(elbo, here)
    # 沒有積分變數時沒有格點要重放
    converged <- settled && !moved && (is.null(E$setup) || abs(value - last) < max(1e-9, 10 * tol) * max(1, abs(value)))
    if (converged || length(elbo) >= max_iter) break
    last <- value
    cap <- cap * 2
  }
  if (drop < -1e-7) warning("jaba: the lower bound of cond_vi() went down between two sweeps. Please report this model", call. = FALSE)
  if (!converged) {
    warn_as("jaba_not_converged", sprintf("cond_vi() did not converge in %d sweeps (converged = FALSE). Use a larger `max_iter`", length(elbo)))
  }
  vi_result(E, Q, now$e, elbo, drop, converged)
}

# q 的下界，與算它時每個人的節點權重
vi_state <- function(E, Q) {
  e <- vi_estep(E, Q)
  value <- sum(e$ll) + vi_rest(E, Q)
  if (is.nan(value)) {
    stop("jaba: the lower bound of cond_vi() is not finite. Give other starting values in `init`, for example a cond_ecm() fit", call. = FALSE)
  }
  list(value = value, e = e)
}

# 連續三個 q 的外插。參數是常態的 mu、log(sigma) 與反 Gamma 的 log(scale)
vi_extrapolate <- function(E, path) {
  pack <- function(Q) unlist(lapply(Q, \(q) if (q$form == "normal") c(q$mu, log(q$sigma)) else log(c(q$scale, q$aux_scale))), use.names = FALSE)
  u <- lapply(path, pack)
  r <- u[[2]] - u[[1]]
  d <- u[[3]] - 2 * u[[2]] + u[[1]]
  ok <- is.finite(r) & is.finite(d)
  if (!any(ok) || sum(d[ok]^2) == 0) return(NULL)
  alpha <- -sqrt(sum(r[ok]^2) / sum(d[ok]^2))
  if (!is.finite(alpha) || alpha > -1.01) return(NULL)
  x <- u[[3]]
  x[ok] <- u[[1]][ok] - 2 * alpha * r[ok] + alpha^2 * d[ok]
  Q <- path[[3]]
  at <- 0
  take <- function(n) {
    at <<- at + n
    x[at - n + seq_len(n)]
  }
  for (v in names(Q)) {
    q <- Q[[v]]
    n <- length(q$mean)
    Q[[v]] <- if (q$form == "normal") q_normal(take(n), exp(take(n)), E$blocks[[v]], q) else
      q_scale(E$blocks[[v]], q$shape, exp(take(n)), q$aux_shape, if (!is.null(q$aux_scale)) exp(take(n)))
  }
  if (all(vapply(Q, \(q) all(is.finite(c(q$mean, q$scale))), logical(1)))) Q
}

vi_result <- function(E, Q, e, elbo, drop, converged) {
  cm <- E$cm
  values <- cm$values
  for (v in names(Q)) values[[v]][] <- Q[[v]]$mean
  out <- list(q = Q, elbo = elbo, converged = converged, iterations = length(elbo), monotone = drop, eap = NULL, psd = NULL)
  if (!is.null(E$setup)) {
    X <- E$setup$node_array
    D <- dim(X)[3]
    eap <- vapply(seq_len(D), \(j) rowSums(e$W * X[, , j]), numeric(nrow(e$W)))
    eap <- matrix(eap, ncol = D)
    psd <- matrix(vapply(seq_len(D), \(j) sqrt(pmax(rowSums(e$W * (X[, , j] - eap[, j])^2), 0)), numeric(nrow(e$W))), ncol = D)
    values <- set_joint(E$setup, values, eap)
    if (D > 1) dimnames(eap) <- dimnames(psd) <- list(NULL, E$latent)
    out$eap <- if (D == 1) as.vector(eap) else eap
    out$psd <- if (D == 1) as.vector(psd) else psd
    out$weights <- e$W
  }
  out$values <- values
  structure(c(out, list(cm = cm, plan = E$plan, frame = E)), class = "jaba_cond_vi")
}

# ---- 模型整理成乘積之和 ---------------------------------------------------------------

vi_stop <- function(...) stop("jaba: cond_vi() ", ..., call. = FALSE)

vi_other <- "Use cond_ecm() or cond_gibbs()"

vi_setup <- function(cm, plan, n_nodes) {
  if (!is.null(cm$cml)) vi_stop("does not work with conditional likelihood (cml). ", vi_other)
  if (length(cm$latent$sum) > 0) {
    vi_stop(sprintf("has no step for the discrete variable `%s`. ", cm$latent$sum[1]), vi_other)
  }
  free <- lapply(stats::setNames(nm = cm$est_vars), \(v) free_mask(cm, v, length(cm$values[[v]])))
  latent <- cm$latent$quadrature
  unknown <- Filter(\(v) any(free[[v]]) || v %in% latent, cm$est_vars)
  E <- list(cm = cm, plan = plan, latent = latent, free = free, unknown = unknown, blocks = list())
  for (v in setdiff(unknown, latent)) E$blocks[[v]] <- vi_block(cm, plan[[v]], free[[v]], unknown)
  for (v in latent) if (!identical(cm$families[[plan[[v]]$prior_decl]]$type, "gauss")) {
    vi_stop(sprintf("needs an untruncated normal() prior for the quadrature() variable `%s`. ", v), vi_other)
  }
  stoch <- which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1)))
  E$decls <- lapply(stoch, \(k) vi_decl(E, k))
  E$constant <- sum(vapply(E$decls, \(D) if (is.numeric(D)) D else 0, numeric(1)))
  E$decls <- Filter(is.list, E$decls)
  # 每個區塊由哪些宣告更新
  for (v in names(E$blocks)) {
    b <- E$blocks[[v]]
    E$blocks[[v]]$from <- which(vapply(E$decls, \(D) if (b$form == "normal") v %in% D$vars else identical(D$scale_var, v), logical(1)))
  }
  if (length(latent) > 0) {
    check_node_names(n_nodes, latent)
    E$setup <- joint_latent_setup(cm, plan, latent, list(), n_nodes, adaptive = TRUE)
    # 節點的先驗密度由宣告自己算
    E$setup$prior_known <- FALSE
    E$setup$adaptive <- TRUE
    E$cols <- lapply(E$setup$parts, `[[`, "cols")
    for (i in seq_along(E$decls)) if (E$decls[[i]]$latent) {
      unit <- E$setup$row_unit[[as.character(E$decls[[i]]$k)]]
      if (anyNA(unit)) check_unit_rows(cm, E$setup)
      E$decls[[i]]$unit <- unit
    }
  }
  E
}

# 一個區塊的 q 的形式
vi_block <- function(cm, b, free, unknown) {
  v <- b$var
  d <- cm$ir$decls[[b$prior_decl]]
  a <- jaba.ir::ir_dist_args(d)
  no <- function(why, instead) vi_stop(sprintf("has no closed form for `%s`: %s. ", v, why), instead)
  if (!is.null(cm$ordered[[v]])) no("it is ordered()", vi_other)
  constant <- !any(unlist(lapply(a, all.vars)) %in% unknown)
  if (d$dist == "dnorm") {
    if (d$truncated && !constant) no("its prior is truncated and has unknown parameters", vi_other)
    bounds <- decl_bounds(cm, b$prior_decl, cm$values)
    at <- cm$elem_of_row[[b$prior_decl]]
    n <- length(free)
    return(list(var = v, form = "normal", free = free, lower = replace(rep(-Inf, n), at, bounds$lower), upper = replace(rep(Inf, n), at, bounds$upper)))
  }
  form <- switch(d$dist, d_half_t_var = , dinvgamma = "variance", d_half_t = "sd", dgamma = "precision", NA)
  if (is.na(form)) {
    no(sprintf("the prior is not normal(), inv_gamma(), gamma(), half_t() or half_t_var()"),
      "For a standard deviation write half_t(3, scale). Otherwise use cond_ecm() or cond_gibbs()")
  }
  if (d$truncated) no("its prior is truncated", vi_other)
  if (!constant) no("its prior has unknown parameters", vi_other)
  a <- decl_args(cm, b$prior_decl, cm$values)
  at <- cm$elem_of_row[[b$prior_decl]]
  # 固定的元素沒有先驗列：放 1，不進下界
  put <- \(x) replace(rep(1, length(free)), at, x)
  out <- list(var = v, form = form, free = free, at = as.numeric(cm$values[[v]]))
  c(out, if (d$dist %in% c("d_half_t", "d_half_t_var")) list(prior = "half_t", df = put(a$df), scale0 = put(a$scale)) else
    if (d$dist == "dinvgamma") list(prior = "inv_gamma", shape0 = put(a$shape), scale0 = put(1 / a$rate)) else
      list(prior = "inv_gamma", shape0 = put(a$shape), scale0 = put(1 / a$scale)))
}

# 一個宣告：常態列是殘差（y - 平均），logit 與 probit 列是線性預測式，都寫成乘積之和。
# 不讀任何未知數的宣告只給一個數（對數密度的和）
vi_decl <- function(E, k) {
  cm <- E$cm
  d <- cm$ir$decls[[k]]
  own <- d$target %in% E$unknown
  if (!own && !any(all.vars(d$rhs) %in% E$unknown)) return(sum(decl_loglik(cm, k, cm$values)))
  form <- E$blocks[[d$target]]$form
  if (own && !is.null(form) && form != "normal") return(0)
  fam <- cm$families[[k]]
  if (own && d$dist == "dnorm") {
    a <- jaba.ir::ir_dist_args(d)
    fam <- list(type = "gauss", eta = a$mean, scale = a$sd, log_response = FALSE)
  }
  if (d$dist == "dbin" && !fam$type %in% c("logit", "probit")) {
    vi_stop(sprintf("has no closed form for binomial() rows with `probit =` (`%s`). Use `logit =`, or one bernoulli(probit = ) row per trial. ", d$target),
      vi_other)
  }
  if (!fam$type %in% c("gauss", "logit", "probit")) {
    vi_stop(sprintf("has no closed form for the rows of `%s`. They must be normal(), bernoulli() with `logit =` or `probit =`, or binomial() with `logit =`. ",
      d$target), vi_other)
  }
  n <- d$n_rows
  terms <- vi_terms(fam$eta, E, d$target)
  refs <- unique(unlist(lapply(terms, `[[`, "refs")))
  elem <- lapply(refs, \(r) vi_ref_elem(cm, k, r))
  vars <- vapply(refs, vi_ref_var, character(1))
  coef <- lapply(terms, \(x) rep_len(as.numeric(eval_decl_short(cm, k, x$coef, cm$values)), if (length(all.vars(x$coef)) == 0) 1 else n))
  terms <- lapply(terms, \(x) match(x$refs, refs))
  if (length(vars) > 0) {
    bad <- vars[vars %in% names(E$blocks) & !vapply(vars, \(v) identical(E$blocks[[v]]$form, "normal"), logical(1)) & !vars %in% E$latent]
    if (length(bad) > 0) vi_stop(sprintf("has no closed form for `%s`: it is a scale, and the mean of `%s` reads it. ", bad[1], d$target), vi_other)
  }
  if (fam$type == "gauss") {
    # 殘差 = 反應 - 平均
    coef <- lapply(coef, `-`)
    if (own) {
      refs <- c(refs, d$target)
      vars <- c(vars, d$target)
      elem <- c(elem, list(cm$elem_of_row[[k]]))
      terms <- c(terms, list(length(refs)))
      coef <- c(coef, list(1))
    } else {
      y <- decl_target(cm, k, cm$values)
      terms <- c(terms, list(integer()))
      coef <- c(coef, list(if (isTRUE(fam$log_response)) log(y) else y))
    }
  }
  twice <- vars[duplicated(vars)]
  if (length(twice) > 0) {
    vi_stop(sprintf("has no closed form for `%s`: a row of `%s` reads two of its elements. ", twice[1], d$target), vi_other)
  }
  # 係數是 0 的項不必算
  keep <- vapply(coef, \(x) any(x != 0), logical(1))
  out <- list(k = k, target = d$target, type = fam$type, n = n, terms = terms[keep], coef = coef[keep], vars = unname(vars), elem = elem,
    latent = any(vars %in% E$latent), own = own)
  if (fam$type == "gauss") {
    out <- c(out, vi_scale(E, k, fam$scale))
    if (isTRUE(fam$log_response)) out$offset <- -log(decl_target(cm, k, cm$values))
  } else {
    y <- decl_target(cm, k, cm$values)
    size <- eval_decl(cm, k, fam$size %||% 1, cm$values)
    out <- c(out, list(size = size, y = y, kappa = y - size / 2, offset = if (fam$type == "logit") lchoose(size, y) else 0))
  }
  out
}

# 常態列的變異數 c * v^p：v 是變異數（p = 1）、標準差（2）或精確度（-1）。回傳 c 與 v 的元素
vi_scale <- function(E, k, expr) {
  cm <- E$cm
  target <- cm$ir$decls[[k]]$target
  vars <- intersect(all.vars(expr), E$unknown)
  n <- cm$ir$decls[[k]]$n_rows
  if (length(vars) == 0) return(list(scale_var = NULL, var_c = rep_len(eval_decl_short(cm, k, expr, cm$values), n)^2))
  v <- vars[1]
  no <- function(why) vi_stop(sprintf("has no closed form for `%s`: %s. ", v, why), vi_other)
  form <- E$blocks[[v]]$form
  if (length(vars) > 1) no(sprintf("the spread of `%s` also reads `%s`", target, vars[2]))
  if (is.null(form) || form == "normal") {
    vi_stop(sprintf("has no closed form for `%s`: the spread of `%s` reads it, and its prior is normal. ", v, target),
      "For a standard deviation write half_t(3, scale), for a variance half_t_var(3, scale) or inv_gamma(). Otherwise use cond_ecm() or cond_gibbs()")
  }
  refs <- vi_refs(expr, v)
  if (length(refs) != 1) no(sprintf("a row of `%s` reads two of its elements", target))
  at <- function(x) {
    values <- cm$values
    values[[v]][] <- x
    eval_decl(cm, k, expr, values)^2
  }
  power <- c(variance = 1, sd = 2, precision = -1)[[form]]
  one <- at(1)
  if (max(abs(at(2) / one / 2^power - 1), abs(at(5) / one / 5^power - 1)) > 1e-10) {
    write <- c(variance = "sqrt(%s)", sd = "%s", precision = "1 / sqrt(%s)")[[form]]
    no(sprintf("its prior is that of a %s, so the standard deviation of `%s` must be `%s` times data",
      c(variance = "variance", sd = "standard deviation", precision = "precision")[[form]], target, sprintf(write, v)))
  }
  list(scale_var = v, var_c = one, scale_elem = vi_ref_elem(cm, k, refs))
}

# 式子裡對變數的引用：a[item[i]] 或 cc，寫成文字
vi_refs <- function(e, vars) {
  if (is.name(e)) return(if (as.character(e) %in% vars) as.character(e))
  if (!is.call(e)) return(NULL)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) %in% vars) return(deparse1(e))
  unique(unlist(lapply(as.list(e)[-1], \(a) if (!identical(a, quote(expr = ))) vi_refs(a, vars))))
}

vi_ref_var <- function(ref) sub("\\[.*$", "", ref)

vi_ref_elem <- function(cm, k, ref) {
  v <- vi_ref_var(ref)
  values <- cm$values
  values[[v]][] <- seq_along(values[[v]])
  out <- tryCatch(eval_decl(cm, k, str2lang(ref), values), error = function(e) NULL)
  if (is.null(out)) {
    vi_stop(sprintf("has no closed form for `%s`: a row of `%s` reads several of its elements. ", v, cm$ir$decls[[k]]$target), vi_other)
  }
  as.integer(out)
}

# 展開成乘積之和：list(list(coef = 只含資料的式子, refs = 引用的文字))
vi_terms <- function(e, E, target) {
  no <- function(e) {
    vi_stop(sprintf("needs predictors that are sums of products of parameters. `%s` in the predictor of `%s` is not. ", deparse1(e), target), vi_other)
  }
  times <- function(x, y) if (identical(x, 1)) y else if (identical(y, 1)) x else call("*", x, y)
  product <- function(p, q, e) {
    unlist(lapply(p, \(x) lapply(q, \(y) {
      if (length(intersect(x$refs, y$refs)) > 0) no(e)
      list(coef = times(x$coef, y$coef), refs = c(x$refs, y$refs))
    })), recursive = FALSE)
  }
  walk <- function(e) {
    if (!any(all.vars(e) %in% E$unknown)) return(list(list(coef = e, refs = character())))
    if (is.name(e)) return(list(list(coef = 1, refs = as.character(e))))
    f <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    if (f == "[") {
      if (!is.name(e[[2]]) || any(unlist(lapply(as.list(e)[-(1:2)], all.vars)) %in% E$unknown)) no(e)
      return(list(list(coef = 1, refs = deparse1(e))))
    }
    if (f == "(") return(walk(e[[2]]))
    if (f %in% c("+", "-") && length(e) == 2) return(if (f == "+") walk(e[[2]]) else product(list(list(coef = -1, refs = character())), walk(e[[2]]), e))
    if (f == "+") return(c(walk(e[[2]]), walk(e[[3]])))
    if (f == "-") return(c(walk(e[[2]]), product(list(list(coef = -1, refs = character())), walk(e[[3]]), e)))
    if (f == "*") return(product(walk(e[[2]]), walk(e[[3]]), e))
    if (f == "/" && !any(all.vars(e[[3]]) %in% E$unknown)) {
      return(product(walk(e[[2]]), list(list(coef = call("/", 1, call("(", e[[3]])), refs = character())), e))
    }
    no(e)
  }
  out <- walk(e)
  # 同樣的乘積合成一項
  key <- vapply(out, \(x) paste(sort(x$refs), collapse = "\r"), character(1))
  lapply(unique(key), \(s) {
    same <- out[key == s]
    list(coef = Reduce(\(a, b) call("+", a, b), lapply(same, `[[`, "coef")), refs = sort(same[[1]]$refs))
  })
}

# ---- 動差 --------------------------------------------------------------------------

# 宣告的每個引用的平均與二階動差，照列排。X 是積分變數的值（人 × 節點 × 維度，或人 × 維度）
vi_moments <- function(E, Q, D, X = NULL) {
  lapply(seq_along(D$vars), \(j) {
    v <- D$vars[j]
    if (v %in% E$latent) {
      x <- if (length(dim(X)) == 3) X[D$unit, , E$cols[[v]]] else X[D$unit, E$cols[[v]]]
      return(list(m = x, m2 = x^2))
    }
    e <- D$elem[[j]]
    list(m = Q[[v]]$mean[e], m2 = (Q[[v]]$mean^2 + Q[[v]]$sd^2)[e])
  })
}

# E[(s 項) (t 項)]：兩項都有的引用用二階動差
vi_pair <- function(D, M, s, t, skip = 0L) {
  a <- setdiff(D$terms[[s]], skip)
  b <- setdiff(D$terms[[t]], skip)
  out <- D$coef[[s]] * D$coef[[t]]
  for (j in union(a, b)) out <- out * (if (j %in% a && j %in% b) M[[j]]$m2 else M[[j]]$m)
  out
}

vi_first <- function(D, M, terms = seq_along(D$terms), skip = 0L) {
  out <- 0
  for (t in terms) {
    x <- D$coef[[t]]
    for (j in setdiff(D$terms[[t]], skip)) x <- x * M[[j]]$m
    out <- out + x
  }
  out
}

# E[f^2]，f 是全部的項的和
vi_square <- function(D, M) {
  out <- 0
  n <- length(D$terms)
  for (s in seq_len(n)) for (t in s:n) out <- out + (if (s == t) 1 else 2) * vi_pair(D, M, s, t)
  pmax(out, 0)
}

# 引用 j 的係數 c1 與其餘 r0：f = r0 + c1 x。給 E[c1]、E[c1^2]、E[c1 r0]
vi_slope <- function(D, M, j) {
  has <- vapply(D$terms, \(x) j %in% x, logical(1))
  on <- which(has)
  off <- which(!has)
  c2 <- cr <- 0
  for (s in on) for (t in on) c2 <- c2 + vi_pair(D, M, s, t, skip = j)
  for (s in on) for (t in off) cr <- cr + vi_pair(D, M, s, t, skip = j)
  list(c1 = vi_first(D, M, on, skip = j), c2 = c2, cr = cr)
}

# 變異數的 E[1 / v] 與 E[log v]，每列一個
vi_precision <- function(Q, D) {
  if (is.null(D$scale_var)) return(list(w = 1 / D$var_c, l = log(D$var_c)))
  q <- Q[[D$scale_var]]
  e <- D$scale_elem
  list(w = q$e_inv[e] / D$var_c, l = log(D$var_c) + q$e_log[e])
}

# E_q[log p] 的下界，每列（每個節點）一個
vi_rows <- function(E, Q, D, M) {
  s2 <- vi_square(D, M)
  out <- switch(D$type,
    gauss = {
      p <- vi_precision(Q, D)
      -0.5 * p$w * s2 - 0.5 * p$l - 0.5 * log(2 * pi)
    },
    logit = {
      c <- sqrt(s2)
      D$kappa * vi_first(D, M) - D$size * (c / 2 + log1p(exp(-c)))
    },
    probit = {
      m <- vi_first(D, M)
      stats::pnorm(ifelse(D$y > 0.5, 1, -1) * m, log.p = TRUE) - (s2 - m^2) / 2
    })
  out <- out + (D$offset %||% 0)
  # 全部都是純量時（沒有索引的宣告）補成每列一個
  if (length(out) == 1) rep(out, D$n) else out
}

vi_by_unit <- function(x, D, n) {
  if (is.matrix(x)) return(if (nrow(x) == n && identical(as.integer(D$unit), seq_len(n))) x else sum_by_nodes(x, D$unit, n))
  sum_by(x, D$unit, n)
}

# ---- 積分變數 ------------------------------------------------------------------------

# 節點放在目前的 q 之下每個人的眾數與曲率（R/ecm.R 的 adapt_setup_numeric()，目標換成 E_q[log p]）
vi_place <- function(E, Q) {
  if (is.null(E$setup)) return(E)
  n <- E$setup$n_units
  E$setup <- adapt_setup_numeric(E$cm, E$setup, E$start %||% E$cm$values, target = function(X) {
    out <- numeric(n)
    for (D in E$decls) if (D$latent) out <- out + vi_by_unit(vi_rows(E, Q, D, vi_moments(E, Q, D, X)), D, n)
    out
  })
  at <- E$setup$node_array[, which.min(rowSums(E$setup$grid_z^2)), ]
  E$start <- set_joint(E$setup, E$start %||% E$cm$values, matrix(at, n))
  E
}

# 每個人的 q：節點的權重 W 與正規化常數的對數 ll
vi_estep <- function(E, Q) {
  if (is.null(E$setup)) return(list(ll = 0))
  n <- E$setup$n_units
  LL <- E$setup$log_prior_nodes
  for (D in E$decls) if (D$latent) LL <- LL + vi_by_unit(vi_rows(E, Q, D, vi_moments(E, Q, D, E$setup$node_array)), D, n)
  ll <- row_logsumexp(LL)
  list(W = exp(LL - ll), ll = ll)
}

# 下界裡不屬於任何人的部分：其他宣告、先驗與 q 的熵
vi_rest <- function(E, Q) {
  out <- E$constant
  for (D in E$decls) if (!D$latent) out <- out + sum(vi_rows(E, Q, D, vi_moments(E, Q, D)))
  for (v in names(Q)) out <- out + vi_block_bound(E$blocks[[v]], Q[[v]], E, v)
  out
}

# 一個區塊的熵；變異數再加先驗，截斷的常態再減先驗的截斷機率
vi_block_bound <- function(b, q, E, v) {
  if (b$form == "normal") {
    out <- sum(q$entropy[b$free])
    if (any(is.finite(c(b$lower, b$upper)))) {
      k <- E$plan[[v]]$prior_decl
      out <- out - sum(log_trunc_mass(dist_entry("dnorm"), decl_bounds(E$cm, k, E$cm$values), decl_args(E$cm, k, E$cm$values)))
    }
    return(out)
  }
  e_log <- q$e_log
  e_inv <- q$e_inv
  prior <- if (b$prior == "inv_gamma") {
    b$shape0 * log(b$scale0) - lgamma(b$shape0) - (b$shape0 + 1) * e_log - b$scale0 * e_inv
  } else {
    # v ~ IG(df / 2, df / u)、u ~ IG(1 / 2, 1 / A^2)
    u_log <- log(q$aux_scale) - digamma(q$aux_shape)
    u_inv <- q$aux_shape / q$aux_scale
    (b$df / 2) * (log(b$df) - u_log) - lgamma(b$df / 2) - (b$df / 2 + 1) * e_log - b$df * u_inv * e_inv -
      log(b$scale0) - lgamma(0.5) - 1.5 * u_log - u_inv / b$scale0^2 + ig_entropy(q$aux_shape, q$aux_scale)
  }
  # 先驗與熵都用變異數的尺度寫，換變數的 Jacobian 在兩者之間抵消
  sum((prior + ig_entropy(q$shape, q$scale))[b$free])
}

ig_entropy <- function(a, b) a + log(b) + lgamma(a) - (1 + a) * digamma(a)

# ---- 更新 --------------------------------------------------------------------------

vi_update <- function(E, Q, e, v) {
  b <- E$blocks[[v]]
  n <- length(b$free)
  prec <- num <- count <- numeric(n)
  add <- function(D, x, elem) {
    # 讀到積分變數的列：對節點取期望
    if (D$latent) x <- rowSums(e$W[D$unit, , drop = FALSE] * x)
    sum_by(rep_len(as.numeric(x), D$n), elem, n)
  }
  for (i in b$from) {
    D <- E$decls[[i]]
    M <- vi_moments(E, Q, D, E$setup$node_array)
    if (b$form != "normal") {
      num <- num + add(D, vi_square(D, M) / D$var_c, D$scale_elem) / 2
      count <- count + tabulate(D$scale_elem, n) / 2
      next
    }
    j <- match(v, D$vars)
    s <- vi_slope(D, M, j)
    if (D$type == "gauss") {
      w <- vi_precision(Q, D)$w
      p <- w * s$c2
      h <- -w * s$cr
    } else if (D$type == "logit") {
      w <- pg_mean(D$size, sqrt(vi_square(D, M)))
      p <- w * s$c2
      h <- D$kappa * s$c1 - w * s$cr
    } else {
      p <- s$c2
      m <- vi_first(D, M)
      # probit_latent_mean() 的結果照 y 的形狀
      y <- if (is.matrix(m)) matrix(D$y, nrow(m), ncol(m)) else D$y
      h <- probit_latent_mean(y, m) * s$c1 - s$cr
    }
    prec <- prec + add(D, p, D$elem[[j]])
    num <- num + add(D, h, D$elem[[j]])
  }
  if (b$form == "normal") return(q_normal(num / prec, 1 / sqrt(prec), b, Q[[v]]))
  if (b$prior == "inv_gamma") return(q_scale(b, b$shape0 + count, b$scale0 + num))
  aux_shape <- (b$df + 1) / 2
  aux_scale <- b$df * Q[[v]]$e_inv + 1 / b$scale0^2
  q_scale(b, b$df / 2 + count, b$df * aux_shape / aux_scale + num, aux_shape + 0 * num, aux_scale)
}

# 常態的 q，在 [lower, upper] 截斷。固定的元素照舊
q_normal <- function(mu, sigma, b, old = NULL) {
  out <- list(form = "normal", mean = mu, sd = sigma, mu = mu, sigma = sigma, lower = b$lower, upper = b$upper,
    entropy = 0.5 * log(2 * pi * exp(1)) + log(sigma))
  cut <- is.finite(b$lower) | is.finite(b$upper)
  if (any(cut)) {
    lo <- (b$lower - mu) / sigma
    hi <- (b$upper - mu) / sigma
    log_mass <- log_trunc_mass(dist_entry("dnorm"), list(lower = lo, upper = hi), list(mean = 0 * mu, sd = 1 + 0 * mu))
    a <- exp(stats::dnorm(lo, log = TRUE) - log_mass)
    z <- exp(stats::dnorm(hi, log = TRUE) - log_mass)
    ta <- ifelse(is.finite(lo), lo * a, 0)
    tz <- ifelse(is.finite(hi), hi * z, 0)
    out$mean <- ifelse(cut, mu + sigma * (a - z), mu)
    out$sd <- ifelse(cut, sigma * sqrt(pmax(1 + ta - tz - (a - z)^2, 1e-12)), sigma)
    out$entropy <- out$entropy + ifelse(cut, log_mass + (ta - tz) / 2, 0)
  }
  if (!all(b$free)) {
    x <- if (is.null(old)) mu else old$mean
    out$mean[!b$free] <- out$mu[!b$free] <- x[!b$free]
    out$sd[!b$free] <- out$sigma[!b$free] <- 0
  }
  out
}

# 變異數 v ~ IG(shape, scale) 的 q。mean 與 sd 是參數本身的（變異數、標準差或精確度）
q_scale <- function(b, shape, scale, aux_shape = NULL, aux_scale = NULL) {
  inf <- \(ok, x) ifelse(ok, x, Inf)
  m <- switch(b$form,
    variance = list(inf(shape > 1, scale / (shape - 1)), inf(shape > 2, scale / ((shape - 1) * sqrt(pmax(shape - 2, 0))))),
    sd = {
      m1 <- sqrt(scale) * exp(lgamma(pmax(shape - 0.5, 1e-300)) - lgamma(shape))
      list(inf(shape > 0.5, m1), inf(shape > 1, sqrt(pmax(scale / (shape - 1) - m1^2, 0))))
    },
    precision = list(shape / scale, sqrt(shape) / scale))
  out <- list(form = b$form, mean = m[[1]], sd = m[[2]], shape = shape, scale = scale, aux_shape = aux_shape, aux_scale = aux_scale,
    e_inv = shape / scale, e_log = log(scale) - digamma(shape))
  # fix() 固定的元素：已知的值
  if (!all(b$free)) {
    x <- b$at[!b$free]
    v <- switch(b$form, variance = x, sd = x^2, precision = 1 / x)
    out$mean[!b$free] <- x
    out$sd[!b$free] <- 0
    out$e_inv[!b$free] <- 1 / v
    out$e_log[!b$free] <- log(v)
  }
  out
}

# 起點：q 的平均是起始值，標準差 0.1；變異數的 E[v] 是起始值
vi_start <- function(E, init = NULL) {
  cm <- E$cm
  values <- if (is.null(init)) cm$values else grid_init(cm, init)
  lapply(E$blocks, \(b) {
    x <- as.numeric(values[[b$var]])
    if (b$form == "normal") return(q_normal(x, 0 * x + 0.1, b))
    v <- switch(b$form, variance = x, sd = x^2, precision = 1 / x)
    if (b$prior == "inv_gamma") return(q_scale(b, 3 + 0 * v, 2 * v))
    q_scale(b, 3 + 0 * v, 2 * v, 1 + 0 * v, 1 + 0 * v)
  })
}

# ---- 方法 --------------------------------------------------------------------------

vi_elements <- function(fit, what) {
  q <- c(fit$q, held_q(fit$cm))
  unlist(lapply(names(q), \(v) stats::setNames(q[[v]][[what]], elem_names(v, length(q[[v]]$mean), fit$cm))))
}

# 整個固定的變數在表格裡：標準差 0
held_q <- function(cm) {
  lapply(held_whole(cm), \(x) {
    x <- as.numeric(x)
    list(form = "normal", mean = x, sd = 0 * x, mu = x, sigma = 0 * x, lower = -Inf + 0 * x, upper = Inf + 0 * x)
  })
}

#' @rdname cond_vi
#' @param x,object A fit from `cond_vi()`.
#' @param ... Not used.
#' @export
coef.jaba_cond_vi <- function(object, ...) vi_elements(object, "mean")

#' @rdname cond_vi
#' @export
vcov.jaba_cond_vi <- function(object, ...) {
  s <- vi_elements(object, "sd")
  # 固定的元素沒有變異，同 cond_ecm() 給 NA
  s[s == 0] <- NA
  structure(diag(s^2, length(s)), dimnames = list(names(s), names(s)))
}

#' @rdname cond_vi
#' @param level Probability of the central interval.
#' @export
summary.jaba_cond_vi <- function(object, level = 0.95, ...) {
  tail <- (1 - level) / 2
  bound <- function(p) unlist(lapply(c(object$q, held_q(object$cm)), \(q) ifelse(q$sd == 0, q$mean, q_quantile(q, p))), use.names = FALSE)
  m <- coef(object)
  as_cond_table(data.frame(par = names(m), mean = unname(m), sd = unname(vi_elements(object, "sd")), lower = bound(tail), upper = bound(1 - tail)),
    note = vi_note)
}

#' @rdname cond_vi
#' @param parm Variables (`"b"`), elements (`"b[2]"`) or positions; all by default.
#' @export
confint.jaba_cond_vi <- function(object, parm = NULL, level = 0.95, ...) {
  check_level(level)
  tail <- (1 - level) / 2
  # q 自己的分位數：變異數的下限不會是負的。固定的元素沒有區間
  bound <- \(p) unlist(lapply(c(object$q, held_q(object$cm)), \(q) ifelse(q$sd == 0, NA, q_quantile(q, p))), use.names = FALSE)
  out <- cbind(bound(tail), bound(1 - tail))
  dimnames(out) <- list(names(coef(object)), sprintf("%g %%", 100 * c(tail, 1 - tail)))
  out[chosen_elements(parm, rownames(out)), , drop = FALSE]
}

vi_note <- "The standard deviations are too small: q leaves out the correlations between the blocks. Use cond_gibbs() for the posterior"

q_quantile <- function(q, p) {
  if (q$form == "normal") {
    lo <- stats::pnorm((q$lower - q$mu) / q$sigma)
    hi <- stats::pnorm((q$upper - q$mu) / q$sigma)
    return(ifelse(q$sigma == 0, q$mu, q$mu + q$sigma * stats::qnorm(lo + p * (hi - lo))))
  }
  if (q$form == "precision") return(stats::qgamma(p, q$shape, q$scale))
  v <- 1 / stats::qgamma(1 - p, q$shape, q$scale)
  if (q$form == "sd") sqrt(v) else v
}

#' @rdname cond_vi
#' @export
print.jaba_cond_vi <- function(x, ...) {
  cat(sprintf("jaba variational fit: lower bound %.4f, %d sweeps, converged = %s\n", utils::tail(x$elbo, 1), x$iterations, x$converged))
  print(summary(x))
  print_held(x$cm)
  invisible(x)
}

# cond_scores() 用：每個人的平均與標準差
vi_scores <- function(fit) {
  if (is.null(fit$eap)) stop("jaba: the model has no quadrature() variable, so there are no scores", call. = FALSE)
  one <- !is.matrix(fit$eap)
  mean <- if (one) matrix(fit$eap, ncol = 1, dimnames = list(NULL, fit$frame$latent)) else fit$eap
  eap_table(list(mean = mean, sd = as.matrix(fit$psd), unit = unit_column(fit$cm, fit$frame$latent[1], nrow(mean))))
}

# ---- 檢查 --------------------------------------------------------------------------

#' Check a variational fit
#'
#' * `monotone`: the largest relative drop of the lower bound between two
#'   sweeps, in the fit and in runs from random starting values. Coordinate
#'   ascent cannot lower the bound, so a drop is an error in an update;
#' * `mean +/- .05 sd` and `scale x .99, 1.01`: the largest rise of the bound
#'   when one block of `q` is moved a little away from the solution. At a
#'   maximum nothing rises;
#' * `starts`: how much higher the bound gets from the random starting values,
#'   when the fit is run to the end from them. A positive number means that
#'   the fit is a local maximum.
#'
#' @param fit A fit from [cond_vi()].
#' @param n_start Number of random starts.
#' @param sweeps Largest number of sweeps in every random start.
#' @param seed Random seed for the starts.
#' @return A data frame of class `jaba_cond_check`; `attr(x, "passed")` tells
#'   whether all checks passed.
#' @export
cond_check_vi <- function(fit, n_start = 2, sweeps = 1000, seed = NULL) {
  if (!inherits(fit, "jaba_cond_vi")) stop("jaba: `fit` must come from cond_vi()", call. = FALSE)
  E <- fit$frame
  size <- max(1, abs(utils::tail(fit$elbo, 1)))
  bound <- function(Q) sum(vi_estep(E, Q)$ll) + vi_rest(E, Q)
  best <- bound(fit$q)
  shift <- scale <- -Inf
  for (v in names(fit$q)) {
    b <- E$blocks[[v]]
    q <- fit$q[[v]]
    for (s in c(-1, 1)) {
      Q <- fit$q
      if (b$form == "normal") {
        Q[[v]] <- q_normal(q$mu + 0.05 * s * q$sigma, q$sigma, b, q)
        shift <- max(shift, (bound(Q) - best) / size)
      } else {
        Q[[v]] <- q_scale(b, q$shape, q$scale * (1 + 0.01 * s), q$aux_shape, q$aux_scale)
        scale <- max(scale, (bound(Q) - best) / size)
      }
    }
  }
  drop <- fit$monotone
  higher <- if (n_start > 0) -Inf else NA_real_
  worse <- 0
  restore <- if (!is.null(seed)) {
    old <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) get(".Random.seed", globalenv())
    set.seed(seed)
    \() if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv())
  } else \() NULL
  on.exit(restore(), add = TRUE)
  for (i in seq_len(n_start)) {
    start <- jitter_values(E$cm, E$cm$values)
    one <- withCallingHandlers(vi_fit(E, vi_start(E, start[names(E$blocks)]), 1e-10, sweeps),
      jaba_not_converged = \(w) invokeRestart("muffleWarning"))
    drop <- min(drop, one$monotone)
    higher <- max(higher, utils::tail(one$elbo, 1) - best)
  }
  out <- data.frame(check = c("monotone", "mean +/- .05 sd", "scale x .99, 1.01", "starts"),
    worst = c(-drop, max(shift, -1), max(scale, -1), higher), limit = c(1e-8, 1e-8, 1e-8, 1e-3 + 1e-6 * size))
  out$worst[!is.finite(c(-drop, shift, scale, higher))] <- NA
  out$passed <- out$worst <= out$limit
  out$detail <- c("largest relative drop of the bound", "largest relative rise of the bound", "largest relative rise of the bound",
    sprintf("rise of the bound from %d random starts", n_start))
  as_cond_check(out, title = "Checks of cond_vi()")
}
