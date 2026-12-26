# 變分推論（CAVI）：和 cond_gibbs()、cond_ecm() 同一個計畫，第三種用法 --------------------------
#
# Gibbs 從條件分配抽樣，ECM 取它的眾數，CAVI 把 q(x) 設成 exp E_q[log p(x | 其餘)]：
# 形式同條件分配，自然參數換成 q 下的期望。q 假設各區塊獨立。
#   常態區塊      q = N(E[num] / E[prec], 1 / E[prec])，先驗截斷時 q 也截斷
#   logit 列      omega ~ PG(size, c)，c^2 = E[eta^2]；probit 列的 z 是截斷常態
#   變異數區塊    q 是反 Gamma；half-t 先驗用 Huang 與 Wand（2013）的輔助變數
#   機率          beta() 的 q 是 Beta，dirichlet() 的 q 是 Dirichlet
#   節點變數      quadrature()、enumerate() 與其他離散變數：q 沒有形式的限制，是節點上的權重。
#                 積掉的變數給定其餘參數是精確的（collapsed VB），所以下界比每個變數各自一個 q 高
# 模型的整理、動差與每個區塊的更新在 R/cavi_frame.R，線性回應的共變異數在 R/cavi_lr.R。

#' Variational inference
#'
#' `cond_cavi()` approximates the posterior by a product of independent parts
#' and finds the closest such product by coordinate ascent (CAVI). It uses the
#' same model and the same plan as [cond_gibbs()] and [cond_ecm()], and takes
#' about as long as ECM.
#'
#' The means are usually close to those of [cond_gibbs()]. **The standard
#' deviations of the product (`method = "mf"`, mean-field) are too small**,
#' because it leaves out the posterior correlations. `method = "lr"` gives the
#' linear response covariance matrix of Giordano, Broderick and Jordan (2018)
#' for all parameters: the derivative of the means of `q` when a small multiple
#' of a parameter is added to the log posterior. It is exact when the posterior
#' is normal and usually much closer to the posterior otherwise.
#'
#' Each block gets the form of its full conditional:
#'
#' * a normal block gets a normal distribution, truncated when the prior is;
#' * a variance with an `inv_gamma()` or `half_t_var()` prior gets an inverse
#'   gamma distribution. So does the square of a standard deviation with a
#'   `half_t()` prior. A precision with a `gamma()` prior gets a gamma
#'   distribution;
#' * a probability with a `beta()` prior gets a beta distribution, a
#'   `dirichlet()` vector a Dirichlet distribution;
#' * a variable marked `quadrature()` or `enumerate()` gets a distribution of
#'   any form, on moving nodes or on its classes. Several such variables of a
#'   person keep their dependence. This is collapsed variational Bayes: nothing
#'   is lost for these variables when the parameters are given. With
#'   `collapse = FALSE` a `quadrature()` variable gets a normal distribution
#'   and every discrete variable its own class probabilities, and the lower bound
#'   is lower or the same;
#' * a discrete variable without a mark gets its own class probabilities.
#'
#' Rows can be normal, lognormal, Bernoulli with a logit or probit link, or binomial with a
#' logit link. Every predictor must be a sum of products of parameters and data;
#' the part that reads `quadrature()` variables and classes can be any function of them, without jumps in a
#' `quadrature()` variable. `ifelse(condition, a, b)` is a sum of products when no parameter is in the condition.
#' Bernoulli and binomial rows can also read a `beta()` probability (`p = p[item, z[person]]`),
#' and categorical rows a `dirichlet()` vector. Other blocks and rows stop with a
#' message that names them.
#'
#' @section Starting values:
#' The lower bound can have several maxima. Without `init`, `cond_cavi()` runs a few sweeps from
#' several starting values, continues with the best ones, and keeps the solution with the highest bound:
#'
#' * all models start from `cm$values` and from the values that [cond_start()] would use for the coefficients and scales;
#' * a model with classes has 6 to 60 more starts, fewer when the model is large. Most of them give every class the data
#'   of a random unit;
#' * a model with loadings times person parameters that have their own `q` has 3 more, with random person
#'   parameters. At loadings of 0 the algorithm could not move.
#' * when the prior of a coefficient depends on its own unknown class (spike and slab), the other class is tried for every
#'   coefficient at the end.
#'
#' The starts do not depend on the random seed, and the seed is not changed. **Classes that differ little can still
#' have a better solution.** `cond_check_cavi(fit, n_start = 50)` looks for one from other starts.
#'
#' With `init` there is one start. The several starts are used only when all classes are equal there, or when loadings
#' and person parameters are all 0. Without `init` the classes of one
#' `categorical()` variable are ordered by size, the largest first. With `init`
#' they keep the order of the starting values, as in [cond_ecm()].
#'
#' With a prior on the loadings that is symmetric around 0 (`a ~ normal(0, 1)`) the sign of a dimension is
#' arbitrary: changing the sign of all its loadings and of its person parameters gives the same bound. `cond_cavi()`
#' describes one of the two solutions. Give one loading `lower = 0`, or a prior mean above 0, to choose the sign.
#'
#' @section Intervals:
#' With `method = "mf"` the limits are quantiles of `q`. With `method = "lr"` they are
#' quantiles of a distribution of the same form as `q`, with the mean of `q` and the linear
#' response standard deviation. So the limits of a variance are positive, those
#' of a probability are between 0 and 1, and those of a truncated normal
#' parameter are inside its bounds.
#'
#' @param cm A `jaba_cond` object from [cond_model()].
#' @param plan A plan from [cond_plan()].
#' @param collapse `TRUE` keeps the variables marked `quadrature()` or `enumerate()` together, on their nodes.
#'   `FALSE` gives every variable its own distribution (plain mean-field). `NULL`, the default, means `TRUE`
#'   when the model marks such a variable.
#' @param n_nodes Number of quadrature nodes, as in [cond_ecm()]. The nodes move with every person. When the
#'   distribution of a person can have two peaks (a predictor with `theta^2`, Student t rows), one or two `quadrature()`
#'   variables get evenly spaced nodes over the whole distribution, at least as many as are needed. With three or more variables
#'   the nodes lie around one peak. Few nodes make the bound inexact, and it can then fall a little when the nodes move.
#' @param max_iter Largest number of sweeps.
#' @param tol Stop when the relative change of the lower bound is below `tol`.
#' @param init Starting values, as in [cond_ecm()]: a named list of some or all variables, or a fit.
#' @param lr_se `TRUE` also computes the linear response covariance matrix and keeps it in `vcov_lr`. Without it
#'   `vcov(fit, method = "lr")` and `summary(fit, method = "lr")` compute it when they are called.
#' @param lr_max_dim With more free parameters than this, `lr_se = TRUE` does not compute the matrix and says so.
#' @return An object of class `jaba_cond_cavi`, a list with
#' * `q`: for every block of parameters a list with `form` (`"normal"`, `"variance"`,
#'   `"sd"`, `"precision"`, `"beta"`, `"dirichlet"`), `mean` and `sd`, and the parameters: `mu`,
#'   `sigma`, `lower`, `upper` of the normal, `shape` and `scale` of the
#'   inverse gamma distribution of the variance, `shape1` and `shape2` of the beta or `alpha` of the
#'   Dirichlet distribution;
#' * `means`, `sds`: the means and standard deviations of `q`, by variable;
#' * `elbo`: the lower bound of the log evidence after every sweep, and `value`, the last one;
#' * `converged`, `iterations`, `values` (the means, with the most probable class for discrete variables), `start` (starting values
#'   from which the parameters reach this solution, with the same order of the classes) and `start_sd` (the standard deviations of the
#'   normal blocks there), `cm` and `plan`;
#' * `collapsed`, and `method`: `"cvb"` (collapsed) or `"cavi"`;
#' * `eap` and `psd` (means and standard deviations of the `quadrature()` variables), `weights`
#'   (person by node, for collapsed variables) and `posterior` (class probabilities of every discrete variable);
#' * `vcov_lr`: the linear response covariance matrix, or `NULL`;
#' * `monotone`: the largest relative drop of the bound between two sweeps, `same_classes`: groups of classes with the
#'   same parameters, and `frame`: the nodes and the rows as the algorithm uses them.
#'
#' `coef()` gives the means, `vcov()` the covariance matrix, `confint()` intervals, and
#' `summary()` the means, standard deviations and intervals.
#' @references
#' Blei, D. M., Kucukelbir, A., and McAuliffe, J. D. (2017). Variational
#' inference: A review for statisticians. *Journal of the American Statistical
#' Association, 112*(518), 859-877.
#'
#' Durante, D., and Rigon, T. (2019). Conditionally conjugate mean-field
#' variational Bayes for logistic models. *Statistical Science, 34*(3),
#' 472-485.
#'
#' Giordano, R., Broderick, T., and Jordan, M. I. (2018). Covariances,
#' robustness, and variational Bayes. *Journal of Machine Learning Research,
#' 19*(51), 1-49.
#'
#' Minka, T. (2005). *Divergence measures and message passing* (Technical
#' Report MSR-TR-2005-173). Microsoft Research.
#'
#' Teh, Y. W., Newman, D., and Welling, M. (2007). A collapsed variational
#' Bayesian inference algorithm for latent Dirichlet allocation. *Advances in
#' Neural Information Processing Systems, 19*, 1353-1360.
#'
#' Winn, J., and Bishop, C. M. (2005). Variational message passing. *Journal of
#' Machine Learning Research, 6*, 661-694.
#' @seealso [cond_check_cavi()]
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
#' fit <- cond_cavi(cond_model(m, d))
#' fit
#' summary(fit, method = "lr")
#' head(cond_scores(fit))
#' @export
cond_cavi <- function(cm, plan = cond_plan(cm), collapse = NULL, n_nodes = NULL, max_iter = 1000L, tol = 1e-10, init = NULL,
                      lr_se = FALSE, lr_max_dim = 150L) {
  if (!inherits(cm, "jaba_cond")) stop("jaba: `cm` must come from cond_model()", call. = FALSE)
  if (!inherits(plan, "jaba_cond_plan")) stop("jaba: `plan` must come from cond_plan()", call. = FALSE)
  if (!is.null(collapse) && !isTRUE(collapse) && !isFALSE(collapse)) stop("jaba: `collapse` must be TRUE, FALSE or NULL", call. = FALSE)
  if (!is.numeric(tol) || length(tol) != 1 || !isTRUE(tol > 0)) stop("jaba: `tol` must be one positive number", call. = FALSE)
  if (!is.numeric(max_iter) || length(max_iter) != 1 || !isTRUE(max_iter >= 1 && max_iter == round(max_iter))) {
    stop("jaba: `max_iter` must be one whole number, 1 or more", call. = FALSE)
  }
  if (!isTRUE(lr_se) && !isFALSE(lr_se)) stop("jaba: `lr_se` must be TRUE or FALSE", call. = FALSE)
  if (!is.numeric(lr_max_dim) || length(lr_max_dim) != 1 || !isTRUE(lr_max_dim >= 0)) {
    stop("jaba: `lr_max_dim` must be one number, 0 or more", call. = FALSE)
  }
  say_held(cm)
  fit <- keep_seed({
    E <- cavi_setup(cm, plan, collapse, n_nodes)
    cavi_solve(E, init, tol, max_iter)
  })
  if (!is.null(fit$zero)) {
    warn_as("jaba_not_converged", sprintf(paste0("cond_cavi() stopped because the variance that belongs to `%s` goes to 0 (converged = FALSE). ",
      "The rows that read it may have no variation. Use an inv_gamma() prior, or leave these rows out"), fit$zero))
  } else if (fit$drop < -1e-7) warning("jaba: the lower bound of cond_cavi() went down between two sweeps. Please report this model", call. = FALSE)
  if (!fit$converged && is.null(fit$zero)) {
    warn_as("jaba_not_converged", sprintf("cond_cavi() did not converge in %d sweeps (converged = FALSE). Use a larger `max_iter`", length(fit$elbo)))
  }
  cavi_check_possible(fit)
  out <- cavi_result(fit)
  if (length(out$same_classes) > 0) warning("jaba: ", cavi_same_text(out), call. = FALSE)
  if (lr_se) {
    n <- sum(unlist(lapply(E$blocks, `[[`, "free")))
    if (n > lr_max_dim) {
      message(sprintf(paste0("jaba: lr_se = TRUE computed nothing: the model has %d free parameters, more than lr_max_dim = %d. ",
        "vcov(fit, method = \"lr\") computes the matrix"), n, as.integer(min(lr_max_dim, 1e9))))
    } else out$vcov_lr <- cavi_lr_vcov(out)
  }
  out
}

# ---- 起點 ---------------------------------------------------------------------------

# 起點：q 的平均是起始值；變異數的 E[v] 是起始值；機率的 q 像 20 筆資料。
# init 直接給了類別（z = ...）而沒有給全部參數時，參數先從那個分類更新一次
cavi_start <- function(E, init = NULL) {
  cm <- E$cm
  values <- if (is.null(init)) start_scale(cm, E$plan) else grid_init(cm, init)
  given <- if (is.list(init) && !inherits(init, fit_classes)) names(init) else if (!is.null(init)) E$params
  S <- cavi_from(E, values, given = given)
  if (!is.list(init) || inherits(init, fit_classes) || all(E$params %in% given)) return(S)
  for (g in seq_along(E$groups)) {
    G <- E$groups[[g]]
    if (length(G$cont) > 0 || !all(G$vars %in% given)) next
    x <- get_joint(G$setup, values)
    if (nrow(unique(x)) == 1) next
    hit <- matrix(Reduce(`&`, lapply(seq_len(G$dims), \(j) E$X[[g]][, , j] == x[, j])), G$n)
    S$W[[g]] <- (0.9 * matrix(hit, G$n) + 0.1 / ncol(hit)) * is.finite(E$log_nodes[[g]])
    S$W[[g]] <- S$W[[g]] / rowSums(S$W[[g]])
    S$first <- TRUE
  }
  S
}

# sd 是常態區塊的標準差（cavi_start_sd()），不給就算
cavi_from <- function(E, values, sd = NULL, given = NULL) {
  Q <- lapply(E$blocks, \(b) {
    x <- as.numeric(values[[b$var]])
    if (b$form == "normal") return(cavi_q_point(x, b))
    if (b$form == "beta") return(cavi_q_beta(b, 20 * pmax(x, 1e-3), 20 * pmax(1 - x, 1e-3)))
    if (b$form == "dirichlet") return(cavi_q_dirichlet(b, 20 * pmax(x, 1e-3)))
    v <- switch(b$form, variance = x, sd = x^2, precision = 1 / x)
    if (b$prior == "inv_gamma") return(cavi_q_scale(b, 3 + 0 * v, 2 * v))
    cavi_q_scale(b, 3 + 0 * v, 2 * v, 1 + 0 * v, 1 + 0 * v)
  })
  # 其他組的權重：先當成一樣
  W <- lapply(seq_along(E$groups), \(g) {
    on <- if (is.null(E$log_nodes[[g]])) NULL else is.finite(E$log_nodes[[g]]) + 0
    if (!is.null(on)) on / rowSums(on)
  })
  sd <- sd %||% cavi_start_sd(E, Q, W, given)
  for (v in names(sd)) Q[[v]] <- cavi_q_normal(Q[[v]]$mean, sd[[v]], E$blocks[[v]])
  list(Q = Q, W = W, values = values, sd = sd, order = cavi_wake(E, Q))
}

# 常態區塊起始的標準差，跟著資料的單位：元素大小（param_sizes()）的十分之一，不超過其他參數在起始值時的條件標準差
cavi_start_sd <- function(E, Q, W, given = NULL) {
  size <- param_sizes(E$cm)$size
  normal <- names(Filter(\(b) b$form == "normal", E$blocks))
  if (length(normal) == 0) return(list())
  E <- cavi_place(E, Q, W)
  W <- cavi_state(E, Q, W)$W
  # 先驗很窄的類別會把標準差壓到很小，元素就留在 0，類別也跟著留在那裡。使用者給的值照用
  loose <- setdiff(cavi_prior_blocks(E, cavi_open_classes(E)), given)
  lapply(stats::setNames(nm = normal), \(v) {
    if (v %in% loose) return(size[[v]])
    s <- cavi_update(E, Q, W, v)$sigma
    pmin(ifelse(is.finite(s), s, Inf), 0.1 * size[[v]])
  })
}

# 兩個相乘的常態區塊（負荷與沒有積掉的能力）：兩邊都是 0 時走不開，一邊是 0 時先更新這一邊，
# 否則另一邊第一次更新就變成 0。其他不和它相乘的區塊（截距、變異數）在它之前更新
cavi_wake <- function(E, Q) {
  zero <- \(v) all(abs(Q[[v]]$mean[E$blocks[[v]]$free]) <= 1e-6 * Q[[v]]$sigma[E$blocks[[v]]$free])
  asleep <- unique(unlist(lapply(E$pairs, \(p) if (sum(z <- vapply(p, zero, logical(1))) == 1) p[z])))
  if (length(asleep) == 0) return(NULL)
  partner <- unlist(Filter(\(p) any(p %in% asleep), E$pairs))
  c(setdiff(names(Q), partner), asleep)
}

# 走到底。有類別的模型與有兩個常態區塊相乘的模型有好幾個局部最大：從好幾個起點各走 5 輪，最好的幾個再走 15 輪，
# 最好的兩個走到底。沒有給 init 時，cm$values 也是一個起點（start_scale() 換掉的值不一定比較好）
cavi_solve <- function(E, init, tol, max_iter, n_start = NULL) {
  S <- cavi_start(E, init)
  run <- function(S, n = max_iter) cavi_fit(S$E %||% E, S, tol, min(n, max_iter))
  classes <- cavi_open_classes(E)
  same <- \(fit) list()
  if (length(classes) > 0) {
    set.seed(1)
    # 模式本來就分不出的類別（例如 DINA 的兩種組型），和參數的值無關
    away <- run(cavi_jitter(E, S), 1)
    design <- lapply(classes, \(g) class_pairs(same_class_groups(cavi_classes(away$E, away$W, g))))
    same <- function(fit) {
      unlist(lapply(seq_along(classes), \(i) {
        Filter(\(p) !all(class_pairs(list(p)) %in% design[[i]]), same_class_groups(cavi_classes(fit$E, fit$W, classes[i])))
      }), recursive = FALSE)
    }
  }
  done <- function(fit) {
    fit$same <- same(fit)
    fit
  }
  starts <- list(S)
  if (is.null(init)) {
    plain <- enforce_fixed(E$cm, E$cm$values)
    if (!identical(plain[E$params], S$values[E$params])) starts <- c(starts, list(cavi_from(E, plain)))
  } else if (length(E$pairs) == 0 || !cavi_stuck(E, S$Q)) {
    # 使用者的起點照走，除非類別相同
    if (length(same(run(S, 1))) == 0) {
      best <- run(S)
      if (length(same(best)) == 0) return(done(best))
    }
  }
  set.seed(1)
  more <- cavi_more_starts(E, S, classes, n_start)
  if (length(starts) + length(more) == 1) return(done(run(S)))
  best <- cavi_race(c(starts, more), run, max_iter)
  if (is.null(init)) best <- cavi_flip(best, run, classes)
  if (length(classes) > 0 && is.null(init)) best <- cavi_sort_classes(best, tol, max_iter)
  done(best)
}

# 有不知道的類別的那幾組（fix() 可以固定全部的類別）
cavi_open_classes <- function(E) {
  which(vapply(E$groups, \(G) nrow(G$states) > 1 && (length(G$cont) > 0 || any(rowSums(is.finite(G$log_nodes)) > 1)), logical(1)))
}

# 相乘的兩個區塊都是 0
cavi_stuck <- function(E, Q) {
  any(vapply(E$pairs, \(p) all(vapply(p, \(v) all(abs(Q[[v]]$mean[E$blocks[[v]]$free]) <= 1e-6 * Q[[v]]$sigma[E$blocks[[v]]$free]), logical(1))), logical(1)))
}

# spike and slab：每個單位在兩個類別各有一個局部最大，起點再多也很難全部猜對。
# 一次換一個單位的類別，走幾輪，下界比較高才留下
cavi_flip <- function(best, run, classes) {
  E <- best$E
  for (g in classes) {
    own <- cavi_prior_blocks(E, g)
    W <- best$W[[g]]
    if (length(own) == 0 || length(E$groups[[g]]$cont) > 0 || length(W) > 400) next
    found <- FALSE
    for (i in seq_len(nrow(W))) for (c in which(is.finite(E$log_nodes[[g]][i, ]))) {
      S <- best[c("Q", "W", "values", "sd")]
      if (S$W[[g]][i, c] > 0.5) next
      S$E <- E
      S$W[[g]][i, ] <- seq_len(ncol(W)) == c
      for (v in own) S$Q[[v]] <- cavi_update(E, S$Q, S$W, v)
      other <- run(S, 5)
      if (isTRUE(other$value > best$value + 1e-7 * max(1, abs(best$value)))) {
        best <- other
        found <- TRUE
      }
    }
    if (!found) next
    S <- best[c("Q", "W", "E")]
    S$values <- cavi_put_means(best$values, best$Q)
    S$sd <- lapply(Filter(\(q) q$form == "normal", best$Q), `[[`, "sigma")
    best <- run(S)
  }
  best
}

# 起點一起走，每一段留下最好的幾個。算不出來的起點不要
cavi_race <- function(starts, run, max_iter) {
  problem <- NULL
  go <- function(fits, n) {
    out <- lapply(fits, \(f) {
      n <- min(n, max_iter - length(f$elbo))
      if (isTRUE(f$converged) || n < 1) return(f)
      tryCatch(run(f, n), error = function(e) {
        problem <<- problem %||% e
        NULL
      })
    })
    out <- Filter(\(f) !is.null(f) && is.finite(f$value), out)
    if (length(out) == 0) stop(problem %||% simpleError("jaba: the lower bound of cond_cavi() is not finite"))
    out[order(-vapply(out, `[[`, 0, "value"))]
  }
  fits <- go(starts, 5)
  # 從這裡的平均出發的程式會走到同一個解
  fits <- lapply(fits, \(f) {
    f$values <- cavi_put_means(f$values, f$Q)
    f$sd <- lapply(Filter(\(q) q$form == "normal", f$Q), `[[`, "sigma")
    f
  })
  fits <- go(utils::head(fits, max(4, length(fits) %/% 2)), 15)
  # 只有 start_scale() 與 cm$values 兩個起點時，20 輪之後選一個就好
  if (length(starts) == 2) return(go(fits[1], max_iter)[[1]])
  # 分得不清楚的類別走得慢，太早選會選錯
  fits <- go(utils::head(fits, max(3, length(fits) %/% 2)), 60)
  # 走到底的是最好的，加上一個還可能超過它的：不在同一個地方，最近 20 輪升高的 5 倍夠它追上
  best <- fits[[1]]
  chance <- Filter(\(f) {
    gap <- best$value - f$value
    gap > 1e-7 * max(1, abs(best$value)) && 5 * (f$value - f$elbo[max(length(f$elbo) - 20, 1)]) > gap
  }, fits[-1])
  go(c(list(best), utils::head(chance, 1)), max_iter)[[1]]
}

# 其他的起點，個數看模型多大
cavi_more_starts <- function(E, S, classes, n_start = NULL) {
  if (length(classes) == 0 && length(E$pairs) == 0) return(list())
  cells <- sum(vapply(E$shape, \(D) D$n * prod(vapply(E$groups[D$groups], \(G) nrow(G$setup$grid_z), numeric(1))), numeric(1)))
  # 人的節點每一輪都要重算，同樣大小要多花好幾倍時間
  if (any(vapply(E$groups, \(G) length(G$cont) > 0, logical(1)))) cells <- 20 * cells
  n <- n_start %||% min(max(round(4e6 / cells), 6), 60)
  # 沒有積掉的能力：從亂數出發，負荷先更新，和冪次法一樣走到資料最主要的方向
  person <- lapply(seq_len(if (length(E$pairs) > 0) n_start %||% 3 else 0), \(i) {
    size <- param_sizes(E$cm)$size
    big <- unique(vapply(E$pairs, \(p) p[which.max(lengths(size[p]))], ""))
    for (v in big) S$Q[[v]] <- cavi_q_normal(S$Q[[v]]$mean + size[[v]] * stats::rnorm(length(size[[v]])), S$Q[[v]]$sigma, E$blocks[[v]], S$Q[[v]])
    S$order <- c(setdiff(names(S$Q), big), big)
    S
  })
  if (length(classes) == 0) return(person)
  E <- cavi_place(E, S$Q, S$W)
  W <- cavi_state(E, S$Q, S$W)$W
  # 只有類別的組：每個可以的類別都抽得到，也包括在起點時機率小到是 0 的類別
  for (g in classes) if (length(E$groups[[g]]$cont) == 0) {
    on <- is.finite(E$log_nodes[[g]]) + 0
    W[[g]] <- on / rowSums(on)
  }
  own <- cavi_class_blocks(E, classes)
  c(person, lapply(seq_len(n), \(i) {
    how <- i %% 5
    if (how == 0) cavi_jitter(E, S) else if (how == 4) cavi_wild_classes(E, S, W, classes, own) else cavi_seed_classes(E, S, W, classes, own, how)
  }))
}

# 類別自己的參數各自抽亂數：平均是全部單位合起來的值，散布是元素的大小
cavi_wild_classes <- function(E, S, W, classes, own) {
  size <- param_sizes(E$cm)$size
  Q <- S$Q
  for (g in classes) {
    mass <- cavi_classes(E, W, g)
    W[[g]] <- W[[g]] * ifelse(mass > 0, 1 / (rowSums(mass > 0) * mass), 0)[, cavi_state_of(E, g), drop = FALSE]
  }
  for (v in own) {
    b <- E$blocks[[v]]
    q <- Q[[v]] <- cavi_update(E, Q, W, v)
    n <- length(b$free)
    if (b$form == "normal") Q[[v]] <- cavi_q_normal(q$mu + size[[v]] * stats::rnorm(n), pmin(q$sigma, 0.1 * size[[v]]), b, q)
    if (b$form == "beta") {
      p <- stats::runif(n, 0.1, 0.9)
      Q[[v]] <- cavi_q_beta(b, 20 * p, 20 * (1 - p))
    }
    if (b$form == "dirichlet") Q[[v]] <- cavi_q_dirichlet(b, pmax(q$alpha * stats::rexp(n), 1e-3))
  }
  S$Q <- Q
  S$E <- E
  S$values <- cavi_put_means(S$values, Q)
  S$order <- NULL
  S
}

# 起始值打散
cavi_jitter <- function(E, S) {
  spread <- lapply(tryCatch(start_spread(E$cm, E$plan, S$values), error = \(e) list()), \(s) s / 2)
  for (b in E$blocks) if (b$form == "beta") spread[[b$var]] <- 1
  cavi_from(E, jitter_values(E$cm, S$values, spread = spread), S$sd)
}

# 每個類別抽一個單位當種子，類別自己的參數從那個單位的資料得到，再由第一次的節點權重把其他單位分給最像的種子。
# 這樣的起點跟著資料的位置與單位走。how 是 2 時尺度參數從全部的單位得到（分得比較軟）；3 時每個單位隨機分到一個類別
cavi_seed_classes <- function(E, S, W, classes, own, how) {
  Q <- S$Q
  wide <- W
  for (g in classes) {
    mass <- cavi_classes(E, W, g)
    allow <- mass > 0
    n <- nrow(mass)
    P <- 0 * mass
    if (how == 3 || length(classes) > 1) {
      P[cbind(seq_len(n), apply(allow * stats::runif(length(allow)), 1, which.max))] <- 1
    } else {
      for (c in sample(ncol(mass))) {
        free <- which(allow[, c])
        fresh <- free[rowSums(P)[free] == 0]
        if (length(fresh) > 0) free <- fresh
        if (length(free) > 0) P[free[sample.int(length(free), 1)], c] <- 1
      }
    }
    at <- cavi_state_of(E, g)
    each <- \(P) W[[g]] * ifelse(allow, P / mass, 0)[, at, drop = FALSE]
    W[[g]] <- each(P)
    wide[[g]] <- wide[[g]] * ifelse(allow, 1 / (rowSums(allow) * mass), 0)[, at, drop = FALSE]
  }
  for (v in own) {
    scale <- !E$blocks[[v]]$form %in% c("normal", "beta", "dirichlet")
    Q[[v]] <- cavi_update(E, Q, if (scale && how == 2) wide else W, v)
  }
  S$Q <- Q
  S$E <- E
  S$values <- cavi_put_means(S$values, Q)
  S$order <- NULL
  S
}

# 自己的先驗跟著類別變的區塊（spike and slab：lam ~ normal(0, sqrt(gam * v1 + (1 - gam) * v0))）
cavi_prior_blocks <- function(E, classes) {
  intersect(names(E$blocks), unlist(lapply(E$decls, \(D) if (any(D$groups %in% classes)) D$target)))
}

# 每個類別有自己的值的區塊：讀哪個元素或係數跟著類別變
cavi_class_blocks <- function(E, classes) {
  moves <- function(x, at) is.matrix(x) && any(vapply(unique(at), \(c) any(x[, match(c, at)] != x[, match(at[1], at)], na.rm = TRUE), logical(1)))
  hit <- cavi_prior_blocks(E, classes)
  for (D in E$decls) for (h in which(D$groups %in% classes)) {
    at <- cavi_state_of(E, D$groups[h])[D$at[[h]]]
    if (!is.null(D$prob)) {
      if (moves(D$elem, at) || moves(D$y, at)) hit <- c(hit, D$prob)
      next
    }
    for (s in D$scales) if (moves(s$elem, at)) hit <- c(hit, s$var)
    for (j in which(D$vars %in% names(E$blocks))) {
      terms <- vapply(D$terms, \(t) j %in% t, logical(1))
      if (moves(D$elem[[j]], at) || any(vapply(D$coef[terms], moves, logical(1), at = at))) hit <- c(hit, D$vars[j])
    }
  }
  intersect(names(E$blocks), hit)
}

# 第 g 組每個單位每種類別（各種值的組合）的機率
cavi_classes <- function(E, W, g) {
  G <- E$groups[[g]]
  if (length(G$cont) == 0) return(W[[g]])
  at <- cavi_state_of(E, g)
  matrix(vapply(seq_len(nrow(G$states)), \(c) rowSums(W[[g]][, at == c, drop = FALSE]), numeric(G$n)), G$n)
}

# 每個節點是第幾種類別
cavi_state_of <- function(E, g) {
  G <- E$groups[[g]]
  if (length(G$disc) == 0) return(rep(1L, dim(E$X[[g]])[2]))
  key <- \(x) apply(x, 1, paste, collapse = " ")
  match(key(matrix(E$X[[g]][1, , G$disc], ncol = length(G$disc))), key(G$states))
}

# 類別照人數排，最多的在前。把節點的權重換位置再走到底；下界不同（類別不能互換）就維持原樣
cavi_sort_classes <- function(fit, tol, max_iter) {
  E <- fit$E
  g <- which(vapply(E$groups, \(G) length(G$disc) > 0, logical(1)))
  if (length(g) != 1 || length(E$groups[[g]]$disc) != 1 || !is.null(E$cm$fixed[[names(Filter(\(p) p$discrete, E$groups[[g]]$setup$parts))]])) return(fit)
  size <- colSums(cavi_classes(E, fit$W, g))
  o <- order(-size)
  if (!is.unsorted(-size)) return(fit)
  at <- cavi_state_of(E, g)
  from <- integer(length(at))
  for (c in seq_along(o)) from[at == c] <- which(at == o[c])
  S <- fit
  S$W[[g]] <- fit$W[[g]][, from, drop = FALSE]
  G <- E$groups[[g]]
  if (length(G$cont) > 0) {
    E$X[[g]][, , G$cont] <- E$X[[g]][, from, G$cont]
    E$log_nodes[[g]] <- E$log_nodes[[g]][, from, drop = FALSE]
    for (i in G$from) E$decls[[i]] <- cavi_bind(E, E$shape[[i]], E$X)
  }
  for (i in 1:5) for (v in names(S$Q)) S$Q[[v]] <- cavi_update(E, S$Q, S$W, v)
  S$elbo <- numeric()
  new <- cavi_fit(E, S, tol, max_iter)
  new$elbo <- c(fit$elbo[-length(fit$elbo)], new$value)
  swapped <- new$converged && abs(new$value - fit$value) < 1e-6 * max(1, abs(fit$value)) && !is.unsorted(-colSums(cavi_classes(new$E, new$W, g)))
  if (!swapped) return(fit)
  # 換過順序之後，從這些值出發才走到同樣的順序
  new$values <- cavi_put_means(new$values, new$Q)
  new$sd <- lapply(Filter(\(q) q$form == "normal", new$Q), `[[`, "sigma")
  new
}

# ---- 走到收斂 -------------------------------------------------------------------------

# S 是起點：Q、每組節點的權重 W，first 是 TRUE 時先從 W 更新參數
cavi_fit <- function(E, S, tol, max_iter) {
  Q <- S$Q
  W <- S$W
  if (isTRUE(S$first)) {
    for (v in names(Q)) Q[[v]] <- cavi_update(E, Q, W, v)
    S$values <- cavi_put_means(S$values, Q)
  }
  elbo <- as.numeric(S$elbo)
  start <- length(elbo)
  drop <- S$drop %||% 0
  converged <- FALSE
  last <- -Inf
  moves <- length(E$groups) > 0 && length(E$groups[[length(E$groups)]]$cont) > 0
  cap <- if (moves) 5 else Inf
  repeat {
    # 每一回合格點固定，下界不會下降；回合之間格點重新放好
    E <- cavi_place(E, Q, W)
    here <- numeric()
    settled <- FALSE
    now <- cavi_state(E, Q, W)
    if (is.nan(now$value)) {
      stop("jaba: the lower bound of cond_cavi() is not finite. Give other starting values in `init`, for example a cond_ecm() fit", call. = FALSE)
    }
    # 相乘的區塊有一邊是 0 時先更新（cavi_wake()）
    if (length(S$order) > 0) {
      for (v in S$order) Q[[v]] <- cavi_update(E, Q, now$W, v)
      S$order <- NULL
      now <- cavi_state(E, Q, now$W)
    }
    # 每個人的分配離開節點太遠時（R/ecm.R 的 grid_stale()），下界不可信：不採用那個外插，或提早重放格點
    stale <- cavi_stale(E, now$W)
    path <- list(Q)
    repeat {
      # 兩輪之後外插一次（SQUAREM，同 cond_ecm()），下界比較高才採用，所以下界還是不會下降
      if (length(path) == 3) {
        far <- cavi_extrapolate(E, path)
        jump <- if (!is.null(far)) cavi_state(E, far, now$W)
        if (!is.null(jump) && is.finite(jump$value) && jump$value > now$value && !stale(jump$W)) {
          Q <- far
          now <- jump
        }
        path <- list(Q)
      }
      here <- c(here, now$value)
      moved <- stale(now$W)
      if (settled || moved || length(here) >= cap || length(elbo) + length(here) - start >= max_iter) break
      before <- now$value
      for (v in names(Q)) Q[[v]] <- cavi_update(E, Q, now$W, v)
      now <- cavi_state(E, Q, now$W)
      path <- c(path, list(Q))
      size <- max(1, abs(now$value))
      drop <- min(drop, (now$value - before) / size)
      settled <- abs(now$value - before) < tol * size
    }
    W <- now$W
    value <- now$value
    elbo <- c(elbo, here)
    zero <- cavi_zero_scale(E, Q)
    if (!is.null(zero)) break
    # 沒有連續的節點變數時沒有格點要重放
    converged <- settled && !moved && (!moves || abs(value - last) < max(1e-9, 10 * tol) * max(1, abs(value)))
    if (converged || length(elbo) - start >= max_iter) break
    last <- value
    cap <- cap * 2
  }
  list(E = E, Q = Q, W = W, elbo = elbo, value = value, drop = drop, converged = converged, values = S$values, sd = S$sd, zero = zero)
}

# 往 0 走的變異數（資料沒有變異時下界沒有最大值）：標準差不到元素大小的 1e-7 倍
cavi_zero_scale <- function(E, Q) {
  size <- param_sizes(E$cm)$size
  for (v in names(Q)) {
    b <- E$blocks[[v]]
    if (is.null(Q[[v]]$e_inv)) next
    s <- switch(b$form, variance = sqrt(size[[v]]), sd = size[[v]], precision = 1 / sqrt(size[[v]]))
    e <- which(b$free & 1 / sqrt(Q[[v]]$e_inv) < 1e-7 * s)
    if (length(e) > 0) return(elem_names(v, length(b$free), E$cm)[e[1]])
  }
}

# 參數的值換成 q 的平均（平均不是有限的照舊）
cavi_put_means <- function(values, Q) {
  for (v in names(Q)) values[[v]][] <- ifelse(is.finite(Q[[v]]$mean), Q[[v]]$mean, values[[v]])
  values
}

# 節點上的權重離開節點太遠：和放好節點那時比（R/ecm.R 的 grid_stale()）。每種類別的節點各看各的
cavi_stale <- function(E, W) {
  g <- length(E$groups)
  G <- if (g > 0) E$groups[[g]]
  if (length(G$cont) == 0 || G$kinks) return(\(W) FALSE)
  at <- cavi_state_of(E, g)
  given <- function(w) {
    p <- rowSums(w)
    w / ifelse(p > 1e-6, p, NA_real_)
  }
  each <- lapply(unique(at), \(c) {
    on <- which(at == c)
    f <- grid_stale(list(adaptive = TRUE, node_array = E$X[[g]][, on, G$cont, drop = FALSE]), given(W[[g]][, on, drop = FALSE]))
    \(W) f(list(weights = given(W[[g]][, on, drop = FALSE])))
  })
  \(W) any(vapply(each, \(f) f(W), logical(1)))
}

# 連續三個 q 的外插。參數是常態的 mu 與 log(sigma)、反 Gamma 的 log(scale)、Beta 與 Dirichlet 的 log 參數
cavi_extrapolate <- function(E, path) {
  pack <- function(Q) {
    unlist(lapply(Q, \(q) switch(q$form, normal = c(q$mu, log(q$sigma)), beta = log(c(q$shape1, q$shape2)), dirichlet = log(q$alpha),
      log(c(q$scale, q$aux_scale)))), use.names = FALSE)
  }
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
    b <- E$blocks[[v]]
    n <- length(q$mean)
    Q[[v]] <- switch(q$form,
      normal = cavi_q_normal(take(n), exp(take(n)), b, q),
      beta = cavi_q_beta(b, exp(take(n)), exp(take(n))),
      dirichlet = cavi_q_dirichlet(b, exp(take(n))),
      cavi_q_scale(b, q$shape, exp(take(n)), q$aux_shape, if (!is.null(q$aux_scale)) exp(take(n))))
  }
  if (all(vapply(Q, \(q) all(is.finite(c(q$mean, q$scale))), logical(1)))) Q
}

# ---- 結果 ---------------------------------------------------------------------------

cavi_result <- function(fit) {
  E <- fit$E
  Q <- fit$Q
  W <- fit$W
  cm <- E$cm
  values <- cm$values
  shaped <- function(v, x) replace(values[[v]], TRUE, x)
  means <- lapply(stats::setNames(nm = names(Q)), \(v) shaped(v, Q[[v]]$mean))
  sds <- lapply(stats::setNames(nm = names(Q)), \(v) shaped(v, Q[[v]]$sd))
  values[names(Q)] <- means
  eap <- psd <- NULL
  posterior <- list()
  for (g in seq_along(E$groups)) {
    G <- E$groups[[g]]
    X <- E$X[[g]]
    m <- matrix(vapply(seq_len(G$dims), \(j) rowSums(W[[g]] * X[, , j]), numeric(G$n)), G$n)
    for (p in G$setup$parts) if (p$discrete) {
      prob <- lapply(seq_along(p$cols), \(j) vapply(p$levels, \(l) rowSums(W[[g]] * (X[, , p$cols[j]] == l)), numeric(G$n)))
      prob <- matrix(do.call(rbind, lapply(prob, matrix, nrow = G$n)), ncol = length(p$levels), dimnames = list(NULL, p$levels))
      prob[as.vector(p$unit_elems), ] <- prob
      posterior[[p$var]] <- prob
      values[[p$var]][] <- p$levels[max.col(prob, ties.method = "first")]
    } else values[[p$var]][as.vector(p$unit_elems)] <- m[, p$cols]
    if (length(G$cont) == 0) next
    s <- vapply(G$cont, \(j) sqrt(pmax(rowSums(W[[g]] * (X[, , j] - m[, j])^2), 0)), numeric(G$n))
    eap <- m[, G$cont, drop = FALSE]
    psd <- matrix(s, G$n)
    parts <- Filter(\(p) !p$discrete, G$setup$parts)
    names <- unlist(lapply(parts, \(p) if (length(p$cols) == 1) p$var else sprintf("%s_%d", p$var, seq_along(p$cols))))
    colnames(eap) <- colnames(psd) <- names
  }
  # 平均場：quadrature() 變數的平均在 q 裡
  if (is.null(eap)) {
    latent <- intersect(cm$latent$quadrature, names(Q))
    if (length(latent) > 0 && length(unique(lengths(means[latent]))) == 1) {
      eap <- vapply(means[latent], as.numeric, numeric(length(means[[latent[1]]])))
      psd <- vapply(sds[latent], as.numeric, numeric(length(means[[latent[1]]])))
    }
  }
  if (is.matrix(eap) && ncol(eap) == 1) {
    eap <- as.vector(eap)
    psd <- as.vector(psd)
  }
  last <- length(E$groups)
  structure(list(cm = cm, plan = E$plan, collapsed = E$collapsed, method = if (E$collapsed) "cvb" else "cavi", q = Q, means = means, sds = sds,
    values = values, elbo = fit$elbo, value = fit$value, iterations = length(fit$elbo), converged = fit$converged,
    weights = if (E$collapsed) W[[last]], eap = eap, psd = psd, posterior = if (length(posterior) > 0) posterior, vcov_lr = NULL,
    start = fit$values[E$params], start_sd = fit$sd, monotone = fit$drop, same_classes = fit$same, frame = c(E, list(W = W))), class = "jaba_cond_cavi")
}

cavi_same_text <- function(fit) {
  sprintf("classes %s have the same parameters in the best solution of several starting values. The data may support fewer classes",
    show_class_groups(fit$same_classes))
}

# fix() 把機率固定在 0 或 1，資料卻不是這樣：下界是負無限大
cavi_check_possible <- function(fit) {
  for (D in fit$E$decls) {
    if (!is.null(D$cannot) && any(cavi_weights(D, fit$W) * cavi_full(D$cannot, D) > 1e-8)) cavi_impossible(D$target, D$held, fit$E$cm)
    b <- if (!is.null(D$prob)) fit$E$blocks[[D$prob]]
    if (is.null(b) || !any(!b$free & b$at %in% 0:1)) next
    p <- cavi_pick(ifelse(b$free, 0.5, b$at), D$elem)
    hit <- if (D$type == "dirichlet") p == 0 else (p == 0 & D$y > 0) | (p == 1 & D$y < D$size)
    if (length(D$groups) > 0) hit <- cavi_weights(D, fit$W) * cavi_full(hit, D) > 1e-8
    if (any(hit)) cavi_impossible(D$target, D$prob, fit$E$cm)
  }
}

# ---- 方法 --------------------------------------------------------------------------

# 全部參數（固定的也列出來）的 q，整個固定的變數標準差是 0
cavi_all_q <- function(fit) {
  c(fit$q, lapply(held_whole(fit$cm), \(x) {
    x <- as.numeric(x)
    list(form = "normal", mean = x, sd = 0 * x, mu = x, sigma = 0 * x, lower = -Inf + 0 * x, upper = Inf + 0 * x)
  }))
}

cavi_elements <- function(fit, what) {
  q <- cavi_all_q(fit)
  unlist(lapply(names(q), \(v) stats::setNames(q[[v]][[what]], elem_names(v, length(q[[v]]$mean), fit$cm))))
}

#' @rdname cond_cavi
#' @param x,object A fit from `cond_cavi()`.
#' @param ... Not used.
#' @export
coef.jaba_cond_cavi <- function(object, ...) cavi_elements(object, "mean")

# predict() 沒有，說要用什麼
#' @export
predict.jaba_cond_cavi <- function(object, ...) {
  stop("jaba: predict() does not work for a cond_cavi() fit. coef() gives the means of the parameters, cond_scores() those of the persons, and ",
    "fit$posterior the class probabilities", call. = FALSE)
}

#' @rdname cond_cavi
#' @param method Which standard deviations: `"mf"`, those of `q`, which are too small, or `"lr"`, linear response.
#' @export
vcov.jaba_cond_cavi <- function(object, method = c("mf", "lr"), ...) {
  method <- match.arg(method)
  if (method == "lr") return(object$vcov_lr %||% cavi_lr_vcov(object))
  s <- cavi_elements(object, "sd")
  # 固定的元素沒有變異，同 cond_ecm() 給 NA
  s[s == 0] <- NA
  out <- structure(diag(s^2, length(s)), dimnames = list(names(s), names(s)))
  # 一個機率向量的元素在 q 裡相關
  at <- 0
  for (v in names(object$q)) {
    q <- object$q[[v]]
    if (q$form == "dirichlet") {
      e <- which(q$sd > 0)
      row <- object$frame$blocks[[v]]$row[e]
      V <- (diag(q$mean[e], length(e)) - outer(q$mean[e], q$mean[e])) * outer(row, row, "==") / (q$total[e] + 1)
      out[at + e, at + e] <- V
    }
    at <- at + length(q$mean)
  }
  out
}

#' @rdname cond_cavi
#' @param parm Variables (`"b"`), elements (`"b[2]"`) or positions; all by default.
#' @param level Probability of the central interval.
#' @export
confint.jaba_cond_cavi <- function(object, parm = NULL, level = 0.95, method = c("mf", "lr"), ...) {
  check_level(level)
  tab <- cavi_table(object, level, match.arg(method))
  out <- as.matrix(tab[c("lower", "upper")])
  # 固定的元素沒有區間，同其他擬合
  out[cavi_elements(object, "sd") == 0, ] <- NA
  dimnames(out) <- list(tab$par, sprintf("%g %%", 100 * c(0.5 - level / 2, 0.5 + level / 2)))
  out[chosen_elements(parm, rownames(out)), , drop = FALSE]
}

#' @rdname cond_cavi
#' @export
summary.jaba_cond_cavi <- function(object, level = 0.95, method = c("mf", "lr"), ...) {
  method <- match.arg(method)
  check_level(level)
  as_cond_table(cavi_table(object, level, method), note = if (method == "mf") {
    "sd is the mean-field standard deviation, which is too small. summary(fit, method = \"lr\") gives the linear response ones"
  } else "sd is the linear response standard deviation. The mean-field ones of method = \"mf\" are too small")
}

cavi_table <- function(fit, level, method) {
  Q <- cavi_all_q(fit)
  m <- cavi_elements(fit, "mean")
  sd <- unname(cavi_elements(fit, "sd"))
  if (method == "lr") {
    held <- sd == 0
    sd <- unname(sqrt(diag(vcov(fit, method = "lr"))))
    sd[held] <- 0
    at <- 0
    for (v in names(Q)) {
      n <- length(Q[[v]]$mean)
      Q[[v]] <- cavi_widen(Q[[v]], sd[at + seq_len(n)])
      at <- at + n
    }
  }
  bound <- \(p) unlist(lapply(Q, \(q) ifelse(is.na(q$sd), NA, ifelse(q$sd == 0, q$mean, cavi_quantile(q, p)))), use.names = FALSE)
  data.frame(par = names(m), mean = unname(m), sd = sd, lower = bound(0.5 - level / 2), upper = bound(0.5 + level / 2))
}

cavi_quantile <- function(q, p) {
  if (q$form == "normal") {
    lo <- stats::pnorm((q$lower - q$mu) / q$sigma)
    hi <- stats::pnorm((q$upper - q$mu) / q$sigma)
    out <- q$mu + q$sigma * stats::qnorm(lo + p * (hi - lo))
    # 離下界很遠的尾端：用上尾算才不會是 Inf
    up <- which(lo > 0.5)
    lo2 <- stats::pnorm((q$lower - q$mu) / q$sigma, lower.tail = FALSE)
    hi2 <- stats::pnorm((q$upper - q$mu) / q$sigma, lower.tail = FALSE)
    out[up] <- (q$mu + q$sigma * stats::qnorm(lo2 + p * (hi2 - lo2), lower.tail = FALSE))[up]
    # 線性回應的區間：兩邊都有界的是拉長的 Beta（cavi_widen()）
    if (!is.null(q$shape1)) out <- ifelse(is.na(q$shape1), out, q$lower + (q$upper - q$lower) * stats::qbeta(p, q$shape1, q$shape2))
    return(pmin(pmax(out, q$lower), q$upper))
  }
  if (q$form == "beta") return(stats::qbeta(p, q$shape1, q$shape2))
  if (q$form == "dirichlet") return(stats::qbeta(p, q$alpha, q$total - q$alpha))
  if (q$form == "precision") return(stats::qgamma(p, q$shape, q$scale))
  v <- 1 / stats::qgamma(1 - p, q$shape, q$scale)
  if (q$form == "sd") sqrt(v) else v
}

#' @rdname cond_cavi
#' @export
print.jaba_cond_cavi <- function(x, ...) {
  cat(sprintf("jaba variational fit%s: lower bound %.4f, %d sweeps, converged = %s\n",
    if (x$collapsed) sprintf(" (collapsed over %s)", paste(x$frame$groups[[length(x$frame$groups)]]$vars, collapse = ", ")) else "",
    x$value, x$iterations, x$converged))
  if (length(x$same_classes) > 0) cat("note: ", cavi_same_text(x), "\n", sep = "")
  print(summary(x))
  print_held(x$cm)
  invisible(x)
}

# 沒有意義或還沒有的方法：說可以用什麼
cavi_no_method <- function(what, instead) stop(sprintf("jaba: a cond_cavi() fit has no %s. %s", what, instead), call. = FALSE)

#' @export
logLik.jaba_cond_cavi <- function(object, ...) {
  cavi_no_method("log-likelihood, AIC or BIC", "fit$value is a lower bound of the log evidence. cond_ecm() gives a log-likelihood, AIC and BIC")
}

#' @export
plot.jaba_cond_cavi <- function(x, ...) cavi_no_method("plot", "Use plot(fit$elbo) for the lower bound, or plot a cond_ecm() fit")

# cond_scores() 用：每個人的平均與標準差
cavi_scores <- function(fit) {
  if (is.null(fit$eap)) stop("jaba: the model has no quadrature() variable, so there are no scores", call. = FALSE)
  latent <- intersect(fit$cm$latent$quadrature, names(fit$values))
  one <- !is.matrix(fit$eap)
  mean <- if (one) matrix(fit$eap, ncol = 1, dimnames = list(NULL, latent[1])) else fit$eap
  eap_table(list(mean = mean, sd = as.matrix(fit$psd), unit = unit_column(fit$cm, latent[1], nrow(mean))))
}

# ---- 檢查 --------------------------------------------------------------------------

#' Check a variational fit
#'
#' * `monotone`: the largest relative drop of the lower bound between two
#'   sweeps, in the fit and in runs from random starting values. Coordinate
#'   ascent cannot lower the bound, so a drop is an error in an update;
#' * `mean +/- .05 sd` and `scale x .99, 1.01`: the largest rise of the bound
#'   when one block of `q` is moved a little away from the solution: the mean of a normal block, the scale of
#'   a variance, the parameters of a beta or Dirichlet distribution. At a maximum nothing rises;
#' * `starts`: how much higher the bound gets from the random starting values,
#'   when the fit is run to the end from them. A positive number means that
#'   the fit is a local maximum. In a model with classes each start gives every class the data
#'   of one random unit. Use a larger `n_start` there, for example 20.
#'
#' @param fit A fit from [cond_cavi()].
#' @param n_start Number of random starts.
#' @param sweeps Largest number of sweeps in every random start.
#' @param seed Random seed for the starts.
#' @return A data frame of class `jaba_cond_check`; `attr(x, "passed")` tells
#'   whether all checks passed.
#' @export
cond_check_cavi <- function(fit, n_start = 2, sweeps = 1000, seed = NULL) {
  if (!inherits(fit, "jaba_cond_cavi")) stop("jaba: `fit` must come from cond_cavi()", call. = FALSE)
  E <- fit$frame
  size <- max(1, abs(fit$value))
  bound <- \(Q) cavi_state(E, Q, E$W)$value
  best <- bound(fit$q)
  shift <- scale <- -Inf
  for (v in names(fit$q)) {
    b <- E$blocks[[v]]
    q <- fit$q[[v]]
    # 向量的每個元素往不同方向也看一次
    sign <- cos(2.4 * seq_along(q$mean))
    for (s in list(-1, 1, sign, -sign)) {
      up <- 1 + 0.01 * s
      new <- switch(b$form,
        normal = cavi_q_normal(q$mu + 0.05 * s * q$sigma, q$sigma, b, q),
        beta = cavi_q_beta(b, q$shape1 * up, q$shape2),
        dirichlet = cavi_q_dirichlet(b, q$alpha * up),
        cavi_q_scale(b, q$shape, q$scale * up, q$aux_shape, q$aux_scale))
      rise <- (bound(replace(fit$q, v, list(new))) - best) / size
      if (b$form == "normal") shift <- max(shift, rise) else scale <- max(scale, rise)
    }
  }
  drop <- fit$monotone
  higher <- if (n_start > 0) -Inf else NA_real_
  starts <- function() {
    if (!is.null(seed)) set.seed(seed)
    if (n_start == 0) return(list())
    S <- cavi_from(E, fit$values)
    out <- cavi_more_starts(E, S, cavi_open_classes(E), n_start)
    if (length(out) > 0) out else lapply(seq_len(n_start), \(i) cavi_from(E, jitter_values(E$cm, fit$values), S$sd))
  }
  for (S in if (is.null(seed)) starts() else keep_seed(starts())) {
    one <- cavi_fit(S$E %||% E, S, 1e-10, sweeps)
    drop <- min(drop, one$drop)
    higher <- max(higher, one$value - best)
  }
  out <- data.frame(check = c("monotone", "mean +/- .05 sd", "scale x .99, 1.01", "starts"),
    worst = c(-drop, max(shift, -1), max(scale, -1), higher), limit = c(1e-8, 1e-8, 1e-8, 1e-3 + 1e-6 * size))
  out$worst[!is.finite(c(-drop, shift, scale, higher))] <- NA
  out$passed <- out$worst <= out$limit
  out$detail <- c("largest relative drop of the bound", "largest relative rise of the bound", "largest relative rise of the bound",
    sprintf("rise of the bound from %d random starts", n_start))
  as_cond_check(out, title = "Checks of cond_cavi()")
}
