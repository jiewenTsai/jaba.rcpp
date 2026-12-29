# 參數不變性的分數檢定（Merkle & Zeileis, 2013）：人照調節變數排好，去相關後的分數逐人累加，
# 和 Brownian bridge 比。只需要一個 cond_ecm() 的 ML 擬合。計算用 strucchange。

#' Score tests of parameter invariance
#'
#' Tests whether parameters change along a variable of the persons, called the
#' moderator (differential item functioning, measurement invariance), from one
#' fit. The scores of the persons ([estfun][estfun.jaba_cond_ecm]) are put in the
#' order of the moderator, decorrelated and added up. If the parameters are the
#' same for everybody, the sums behave like a Brownian bridge (Merkle and
#' Zeileis, 2013).
#'
#' **Tests.** `"DM"` is the largest sum (double maximum), `"CvM"` the mean of the
#' squared sums (Cramer-von Mises), `"maxLM"` the largest Lagrange multiplier
#' statistic over all cut points between 10% and 90% of the persons, and `"LM"`
#' compares the groups of a factor. `"auto"` takes `"LM"` for a factor and
#' `"DM"` for a number.
#'
#' **Ties.** When persons have the same value of the moderator (age in years, an
#' ordered factor), their order is arbitrary. The sums are then read only where a
#' value ends, so the order of the data makes no difference, and the p-value is
#' that of a Brownian bridge at these points. `"CvM"` weights each value by its number
#' of persons. With more than 200 different values (50 for `"maxLM"`) the
#' p-value for a continuous moderator is used, which is slightly too large.
#'
#' **Decorrelation.** `"block"` uses the covariance matrix of the tested scores
#' only, `"full"` that of all parameters. A moderator made from the response
#' times needs `"block"`, and then only the parameters of the responses can be
#' tested: their scores have mean 0 given the times, those of the time
#' parameters do not.
#'
#' **Impact.** A moderator that is related to the latent variable shifts all
#' difficulties when the model gives everybody the same mean. This is a
#' difference between the persons and not between the items. The function gives a
#' message when the moderator predicts the person estimates and is not in the
#' mean of the latent variable. Put it there
#' (`theta ~ normal(g * z, 1, dim = N)`), fit again and test that fit.
#'
#' With effects of covariates in the mean of the latent variable the test is
#' conservative, because these effects take up a part of the difference. In a
#' simulation with 200 persons, two groups and a difference of 0.8 in two of seven items it rejected
#' in 12 to 17% of the samples, and in 1 to 3% without a difference. A result that is not significant is then
#' weak evidence. Fit the model with the effect as well and compare the two with [anova()][anova.jaba_cond_ecm], or
#' use [cond_lm_test()].
#'
#' **Bends.** A parameter whose estimate lies on a bend of the model (`pmin(a, 1)` with `a` at 1, `abs(a - 1)`)
#' has no score, because the likelihood has a different slope on each side. It is left out with a warning, and the other
#' parameters are tested as if it were known.
#'
#' **Fixed elements.** The test needs scores that belong to persons. A model
#' with `fix(as_data = TRUE)` has data without a person, so the function stops.
#'
#' **Clusters.** With `cluster` the scores are added within clusters, which is
#' right for a moderator with one value per cluster. A moderator that changes
#' within clusters stops with an error.
#'
#' @param fit A fit from [cond_ecm()] with `prior = "ml"`.
#' @param moderator One value per person, a number or a factor (text and
#'   `TRUE`/`FALSE` become factors), in the order of the integrated variable.
#'   When the persons have labels and the moderator has the same names, the names
#'   are used.
#' @param pars The parameters to test together: names of variables
#'   (`c("a", "b")`), names of elements or positions among the columns of
#'   `estfun()`. All by default.
#' @param by The name of an index of the model, for example `"item"`: also test
#'   the parameters of each item on their own, with p-values adjusted by the
#'   method of Holm.
#' @param test `"auto"`, `"DM"`, `"CvM"`, `"maxLM"` or `"LM"`.
#' @param decorrelate `"block"` or `"full"`.
#' @param cluster One cluster label per person.
#' @return A data frame of class `jaba_cond_test` with `parameters`, `n` (number
#'   of parameters), `statistic`, `p.value` and `p.holm`. The attributes `test`,
#'   `decorrelate` and `clusters` hold the settings.
#' @references
#' Merkle, E. C., and Zeileis, A. (2013). Tests of measurement invariance
#' without subgroups: A generalization of classical methods. *Psychometrika*,
#' 78(1), 59-82. \doi{10.1007/s11336-012-9302-4}
#' @seealso [cond_lm_test()] tests a change of a given form.
#' @examples
#' set.seed(1)
#' N <- 300
#' person <- rep(seq_len(N), 5)
#' item <- rep(1:5, each = N)
#' group <- rep(c("a", "b"), length.out = N)
#' eta <- rnorm(N)[person] - c(-1, -0.5, 0, 0.5, 1)[item]
#' y <- rbinom(N * 5, 1, plogis(eta + (item == 2 & group[person] == "b")))
#' model <- jaba.graph::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(model, list(y = y, person = person, item = item, N = N, J = 5))
#' fit <- cond_ecm(cm, prior = "ml")
#' if (requireNamespace("strucchange", quietly = TRUE)) {
#'   cond_score_test(fit, group, by = "item")
#' }
#' @export
cond_score_test <- function(fit, moderator, pars = NULL, by = NULL, test = c("auto", "DM", "CvM", "maxLM", "LM"),
                            decorrelate = c("block", "full"), cluster = NULL) {
  test <- match.arg(test)
  decorrelate <- match.arg(decorrelate)
  need_ml(fit, "cond_score_test()")
  if (missing(moderator)) stop("jaba: give the moderator, one value per person: cond_score_test(fit, z)", call. = FALSE)
  if (!requireNamespace("strucchange", quietly = TRUE)) {
    stop("jaba: cond_score_test() needs the package strucchange: install.packages(\"strucchange\")", call. = FALSE)
  }
  moderator <- check_moderator(fit, moderator)
  if (test == "auto") test <- if (is.factor(moderator)) "LM" else "DM"
  if (test == "LM" && !is.factor(moderator)) {
    stop("jaba: test = \"LM\" compares groups, so the moderator must be a factor. Use factor(), or test = \"maxLM\"", call. = FALSE)
  }
  if (test != "LM" && is.factor(moderator) && !is.ordered(moderator) && nlevels(moderator) > 2) {
    stop(sprintf("jaba: test = \"%s\" needs an order, and the moderator is an unordered factor. Use test = \"LM\", or ordered()", test),
      call. = FALSE)
  }
  S <- estfun.jaba_cond_ecm(fit)
  if (ncol(S) == 0) stop("jaba: no parameter of this fit has scores, so there is nothing to test", call. = FALSE)
  no_bent_pars(fit, pars, colnames(S))
  tested <- chosen_elements(pars, colnames(S))
  check_score_sums(S, if (decorrelate == "block") tested else seq_len(ncol(S)))
  groups <- if (!is.null(by)) elements_by(fit$cm, by, colnames(S)[tested])
  impact_message(fit, moderator, colnames(S)[tested])
  if (!is.null(cluster)) {
    sums <- cluster_scores(S, moderator, cluster)
    S <- sums$scores
    moderator <- sums$moderator
  }
  if (nrow(S) <= length(tested)) {
    stop(sprintf("jaba: %d parameters cannot be tested with %d %s. Choose fewer with `pars`", length(tested), nrow(S),
      if (is.null(cluster)) "persons" else "clusters"), call. = FALSE)
  }
  run <- function(j) score_process_test(S, j, moderator, test, decorrelate)
  out <- data.frame(parameters = if (is.null(pars)) "all" else if (is.character(pars)) paste(pars, collapse = ", ") else "selected",
    n = length(tested), t(run(tested)), p.holm = NA_real_)
  if (!is.null(by)) {
    each <- do.call(rbind, lapply(names(groups), \(g) {
      j <- tested[groups[[g]]]
      data.frame(parameters = g, n = length(j), t(run(j)))
    }))
    each$p.holm <- stats::p.adjust(each$p.value, "holm")
    out <- rbind(out, each)
  }
  what <- if (is.factor(moderator)) sprintf("a factor with %d levels", nlevels(moderator)) else "a number"
  title <- sprintf("Score test of parameter invariance (%s): moderator %s, %s decorrelation%s", test, what, decorrelate,
    if (is.null(cluster)) "" else sprintf(", %d clusters", nrow(S)))
  out <- cond_test_table(out, title)
  attr(out, "test") <- test
  attr(out, "decorrelate") <- decorrelate
  if (!is.null(cluster)) attr(out, "clusters") <- nrow(S)
  out
}

# 使用者點名要檢定的參數在折點上，沒有分數
no_bent_pars <- function(fit, pars, names) {
  if (!is.character(pars)) return(invisible())
  all <- unlist(lapply(fit$plan[fit$setup$params], \(b) coordinate_names(list(b))), use.names = FALSE)
  lost <- setdiff(pars[pars %in% c(all, coordinate_vars(all))], c(names, coordinate_vars(names)))
  if (length(lost) == 0) return(invisible())
  stop(sprintf(paste0("jaba: `%s` has no scores in this fit and cannot be tested: it is fixed, on a bound or on a bend of the model, or the ",
    "likelihood does not read it. The parameters with scores are %s"), lost[1], paste(utils::head(unique(coordinate_vars(names)), 10), collapse = ", ")), call. = FALSE)
}

# 每個參數的分數加起來要是 0，累加才會像 Brownian bridge。不是 0 時解不在極大點上
# 有些參數的分數幾乎完全相關（少數人的 2PL 裡，斜率沒有有限估計值的那一題的 a 與 b）：那個方向上沒有資訊，加總離 0 再近，
# 除以幾乎是 0 的變異還是很大。這時說是哪些參數，不說解不在極大點上
check_score_sums <- function(S, used = seq_len(ncol(S))) {
  size <- sqrt(colSums(S^2))
  on <- size > 0
  if (!any(on) || !all(is.finite(S))) return(invisible())
  Z <- sweep(S[, on, drop = FALSE], 2, size[on], "/")
  ev <- eigen(crossprod(Z), symmetric = TRUE)
  gain <- drop(crossprod(ev$vectors, colSums(Z)))^2 / pmax(ev$values, 1e-15)
  empty <- ev$values < 1e-6
  if (sum(gain[empty]) > 0.1) {
    who <- colnames(S)[on][rowSums(ev$vectors[, empty & gain > 0.01, drop = FALSE]^2) > 0.05]
    if (any(who %in% colnames(S)[used])) {
      warn_as("jaba_scores", "the data have almost no information that separates ", paste(c(utils::head(who, 6), if (length(who) > 6) "..."), collapse = ", "),
        ": their scores are almost perfectly correlated, so the tests that contain them cannot be trusted. Often this is an item whose slope has no finite estimate ",
        "(look for a very large slope). Leave them out with `pars`")
    }
  }
  gain <- sum(gain[!empty])
  if (!isTRUE(gain > 0.1)) return(invisible())
  warn_as("jaba_scores", "the scores do not add up to 0 (a score statistic of ", signif(gain, 2), " for the fit itself), so the estimates are not at ",
    "the maximum of a smooth likelihood, and the p-values can be too small")
}

# 檢定的結果表
cond_test_table <- function(x, title, note = NULL) {
  x <- as_cond_table(x, title, note)
  rownames(x) <- NULL
  class(x) <- c("jaba_cond_test", class(x))
  x
}

unit_word <- function(fit) if (is.null(fit$setup$latent) && !isTRUE(fit$setup$joint)) "observed rows" else "persons"

check_moderator <- function(fit, x) {
  n <- as.integer(if (!is.null(fit$setup$bifactor)) fit$setup$bifactor$n_person else NROW(fit$weights))
  if (n == 0) n <- as.integer(stats::nobs(fit))
  if (is.logical(x) || is.character(x)) x <- stats::setNames(factor(x), names(x))
  if (!is.factor(x) && !is.numeric(x)) stop("jaba: the moderator must be a vector of numbers or a factor", call. = FALSE)
  if (length(x) != n) {
    stop(sprintf("jaba: the moderator has %d values, and the fit has %d %s. Give one value for each of them", length(x), n, unit_word(fit)),
      call. = FALSE)
  }
  if (anyNA(x)) {
    stop(sprintf("jaba: the moderator is missing for %d of the %s (the first is %d). Fit the model without them, then test", sum(is.na(x)),
      unit_word(fit), which(is.na(x))[1]), call. = FALSE)
  }
  x <- order_by_label(fit, x)
  if (is.factor(x)) x <- droplevels(x)
  if (length(unique(x)) < 2) stop("jaba: the moderator has the same value for everybody, so there is nothing to test", call. = FALSE)
  x
}

# 有名稱的調節變數照人的標籤排
order_by_label <- function(fit, x) {
  v <- node_vars(fit$setup)
  labels <- if (length(v) > 0) fit$cm$labels[[v[1]]][[1]]
  if (is.null(names(x)) || is.null(labels)) return(x)
  if (!setequal(names(x), labels)) {
    stop(sprintf("jaba: the names of the moderator are not the labels of `%s` (for example `%s`). Use unname(), or the same names", v[1],
      setdiff(labels, names(x))[1]), call. = FALSE)
  }
  x[match(labels, names(x))]
}

# 調節變數和潛在變數有關、又不在它的平均裡：平均的差別會表現成每一題難度的移動
# 只看和受檢參數出現在同一個宣告裡的潛在變數（由時間算的調節變數和速度當然有關，但不影響作答的參數）
impact_message <- function(fit, moderator, tested) {
  v <- node_vars(fit$setup)
  tested <- unique(coordinate_vars(tested))
  if (length(v) == 0 || is.null(fit$eap)) return(invisible())
  eap <- as.matrix(fit$eap)
  if (nrow(eap) != length(moderator)) return(invisible())
  # 多維的 theta 是一個變數、好幾欄
  if (length(v) == 1) v <- rep(v, ncol(eap))
  Z <- stats::model.matrix(~moderator)[, -1, drop = FALSE]
  reads <- lapply(fit$cm$ir$decls, \(d) if (identical(d$type, "stoch")) unlist(lapply(jaba.graph::ir_dist_args(d), all.vars)))
  for (j in seq_len(min(ncol(eap), length(v)))) {
    if (!any(vapply(reads, \(r) v[j] %in% r && any(tested %in% r), TRUE))) next
    if (stats::sd(eap[, j]) == 0 || mean_reads(fit$cm, v[j], Z)) next
    m <- summary(stats::lm(eap[, j] ~ Z))
    p <- stats::pf(m$fstatistic[1], m$fstatistic[2], m$fstatistic[3], lower.tail = FALSE)
    if (sqrt(m$r.squared) <= 0.1 || p >= 0.001) next
    message(sprintf(paste0("jaba: the moderator is related to `%s` (R = %.2f with its estimates). A difference in the mean of `%s` looks like ",
      "a change of all items. To test the items beyond it, put the moderator z in the mean, %s ~ normal(g * z, ...) with ",
      "g ~ normal(0, 1), fit again and test that fit"), v[j], sqrt(m$r.squared), v[j], v[j]))
  }
  invisible()
}

# v 的先驗裡有沒有資料能線性地組合出 Z 的每一欄
mean_reads <- function(cm, v, Z) {
  k <- defining_decl(cm, v)
  used <- unlist(lapply(jaba.graph::ir_dist_args(cm$ir$decls[[k]])[1], all.vars))
  data <- cm$source$data
  columns <- lapply(data[intersect(used, names(data))], \(x) {
    if (is.data.frame(x)) x <- as.matrix(x)
    if (!is.numeric(x) && !is.logical(x)) x <- as.numeric(factor(x))
    if (is.matrix(x) && nrow(x) == nrow(Z)) return(x)
    if (length(x) != nrow(Z)) return(NULL)
    # 組別的索引：每組一個平均
    if (all(x == round(x)) && length(unique(x)) < 50) stats::model.matrix(~ 0 + factor(as.numeric(x))) else as.numeric(x)
  })
  X <- do.call(cbind, Filter(Negate(is.null), columns))
  if (is.null(X)) return(FALSE)
  left <- stats::lm.fit(cbind(1, X), Z)$residuals
  all(colSums(as.matrix(left)^2) < 0.01 * colSums(sweep(Z, 2, colMeans(Z))^2))
}

cluster_scores <- function(S, moderator, cluster) {
  if (length(cluster) != nrow(S) || anyNA(cluster)) {
    stop(sprintf("jaba: `cluster` must have one label for each of the %d persons, without missing values", nrow(S)), call. = FALSE)
  }
  id <- match(cluster, unique(cluster))
  first <- !duplicated(id)
  changes <- which(as.character(moderator) != as.character(moderator[first][id]))
  if (length(changes) > 0) {
    stop(sprintf("jaba: with `cluster` the moderator must be constant within clusters, and it changes in cluster `%s`. %s",
      cluster[changes[1]], "A moderator of the persons cannot be tested in clustered data"), call. = FALSE)
  }
  list(scores = rowsum(S, id, reorder = TRUE), moderator = moderator[first])
}

# strucchange 的函數要一個有 coef() 的物件
#' @export
coef.jaba_cond_scores <- function(object, ...) stats::setNames(rep(0, ncol(object$S)), colnames(object$S))

score_process_test <- function(S, j, moderator, test, decorrelate) {
  block <- decorrelate == "block"
  obj <- structure(list(S = if (block) S[, j, drop = FALSE] else S), class = "jaba_cond_scores")
  process <- tryCatch(
    strucchange::gefp(obj, fit = NULL, scores = function(x, ...) x$S, order.by = moderator, parm = if (block) seq_along(j) else j,
      sandwich = FALSE),
    error = function(e) stop(sprintf("jaba: the scores of %s are linearly dependent and cannot be tested together. Choose fewer with `pars` (%s)",
      paste(utils::head(colnames(S)[j], 4), collapse = ", "), conditionMessage(e)), call. = FALSE))
  # 有同分的人時，同一個值裡的次序是任意的：只看每個值結束的地方
  if (test != "LM" && anyDuplicated(moderator)) return(tied_process_test(process, moderator, test))
  functional <- switch(test,
    DM = strucchange::maxBB,
    CvM = strucchange::meanL2BB,
    maxLM = strucchange::supLM(0.1),
    LM = strucchange::catL2BB(process))
  # p 值查表，超出表的範圍時 strucchange 給警告並回傳表的端點
  out <- suppressWarnings(strucchange::sctest(process, functional = functional))
  c(statistic = unname(out$statistic), p.value = unname(out$p.value))
}

# ---- 同分 ------------------------------------------------------------------------

tied_process_test <- function(process, moderator, test) {
  n <- length(moderator)
  size <- as.numeric(table(moderator))
  size <- size[size > 0]
  # 最後一個值結束在 1，那裡的累加一定是 0
  end <- cumsum(size)[-length(size)]
  at <- end / n
  B <- matrix(as.matrix(process$process), nrow = n + 1)[end + 1, , drop = FALSE]
  m <- ncol(B)
  if (test == "DM") {
    x <- max(abs(B))
    p <- if (length(at) > 200) as.numeric(strucchange::maxBB$computePval(x, m)) else -expm1(m * log1p(-bridge_max_p(x, at)))
    return(c(statistic = x, p.value = min(max(p, 0), 1)))
  }
  if (test == "CvM") {
    w <- size[-length(size)] / n
    x <- sum(w * rowSums(B^2))
    p <- if (length(at) > 200) as.numeric(strucchange::meanL2BB$computePval(x, m)) else {
      V <- (outer(at, at, pmin) - at %o% at) * sqrt(w %o% w)
      weighted_chisq_p(x, eigen(V, symmetric = TRUE, only.values = TRUE)$values, m)
    }
    return(c(statistic = x, p.value = p))
  }
  inside <- at >= 0.1 & at <= 0.9
  if (!any(inside)) {
    stop("jaba: test = \"maxLM\" needs a cut point with 10% to 90% of the persons below it, and the moderator has none. ",
      "Use test = \"DM\", or factor() and test = \"LM\"", call. = FALSE)
  }
  at <- at[inside]
  x <- max(rowSums(B[inside, , drop = FALSE]^2) / (at * (1 - at)))
  p <- if (length(at) > 50) as.numeric(strucchange::supLM(0.1)$computePval(x, m)) else lm_max_p(x, at, m)
  c(statistic = x, p.value = min(max(p, 0), 1))
}

# (0, x) 上的 Gauss-Legendre 節點
legendre <- function(n, x) {
  i <- seq_len(n - 1)
  A <- matrix(0, n, n)
  A[cbind(i, i + 1)] <- A[cbind(i + 1, i)] <- i / sqrt(4 * i^2 - 1)
  e <- eigen(A, symmetric = TRUE)
  list(x = x * (e$values + 1) / 2, w = x * e$vectors[1, ]^2)
}

# 馬可夫鏈一直留在 (0, x) 裡的機率：start 是第一點的密度，step(k, from, to) 是轉移密度，scale 是每一步的標準差。
# 比節點間距還小的一步當成沒有動
chain_inside <- function(x, start, step, scale) {
  n <- min(400, max(80, ceiling(6 * x / min(scale, 1))))
  g <- legendre(n, x)
  f <- start(g$x)
  for (k in which(scale > 2 * x / n)) f <- as.numeric(crossprod(outer(g$x, g$x, \(from, to) step(k, from, to)), f * g$w))
  sum(f * g$w)
}

# P(max |B(t_k)| > x)，B 是 Brownian bridge。|B| 也是馬可夫鏈
bridge_max_p <- function(x, at) {
  s <- at[-length(at)]
  shrink <- (1 - at[-1]) / (1 - s)
  sd <- sqrt((at[-1] - s) * shrink)
  start <- \(b) 2 * stats::dnorm(b, 0, sqrt(at[1] * (1 - at[1])))
  step <- \(k, from, to) stats::dnorm(to, from * shrink[k], sd[k]) + stats::dnorm(-to, from * shrink[k], sd[k])
  1 - chain_inside(x, start, step, sd)
}

# P(max |B(t_k)|^2 / (t (1 - t)) > x)，B 有 m 維：標準化之後的長度是馬可夫鏈，每一步是非中心卡方
lm_max_p <- function(x, at, m) {
  s <- at[-length(at)]
  r2 <- s * (1 - at[-1]) / (at[-1] * (1 - s))
  start <- \(r) 2 * r * stats::dchisq(r^2, m)
  step <- \(k, from, to) 2 * to / (1 - r2[k]) * stats::dchisq(to^2 / (1 - r2[k]), m, ncp = r2[k] * from^2 / (1 - r2[k]))
  1 - chain_inside(sqrt(x), start, step, sqrt(1 - r2))
}

# P(sum_l lambda_l chi2_m > x)（Imhof 1961）
weighted_chisq_p <- function(x, lambda, m) {
  lambda <- lambda[lambda > 1e-10 * max(lambda)]
  if (length(lambda) == 1) return(stats::pchisq(x / lambda, m, lower.tail = FALSE))
  x <- x / lambda[1]
  lambda <- lambda / lambda[1]
  f <- \(u) {
    a <- outer(lambda, u)
    sin(0.5 * (m * colSums(atan(a)) - x * u)) / (u * exp(m * colSums(log1p(a^2)) / 4))
  }
  # 分段積到包絡小於 1e-9 或 2000 個半週期
  width <- 2 * pi / max(x, 1)
  total <- 0
  for (k in seq_len(2000)) {
    total <- total + stats::integrate(f, (k - 1) * width, k * width, rel.tol = 1e-8, stop.on.error = FALSE)$value
    u <- k * width
    if (exp(-m * sum(log1p((lambda * u)^2)) / 4) < 1e-9) break
  }
  min(max(0.5 + total / pi, 0), 1)
}

# ---- 用索引分組 -------------------------------------------------------------------

# 哪些估計變數用索引 by 讀，在第幾軸：a[item] 是 list(a = 1)，L[item, dim] 是 list(L = 1)
index_axes <- function(cm, by) {
  out <- list()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) %in% cm$est_vars) {
      args <- as.list(e)[-(1:2)]
      hit <- which(vapply(args, \(a) identical(a, as.name(by)) || (is.call(a) && identical(a[[1]], as.name("[")) && identical(a[[2]], as.name(by))), TRUE))
      if (length(hit) > 0) out[[as.character(e[[2]])]] <<- hit[1]
    }
    for (a in as.list(e)) if (!missing(a)) walk(a)
  }
  walk(cm$code)
  out
}

index_names <- function(cm) {
  data <- names(cm$source$data)
  Filter(\(v) length(index_axes(cm, v)) > 0, data)
}

# names 裡的元素照索引 by 分組：每一題一組（位置），名稱是標籤或「item 3」
elements_by <- function(cm, by, names) {
  if (!is.character(by) || length(by) != 1) stop("jaba: `by` is the name of an index of the model, for example \"item\"", call. = FALSE)
  axes <- index_axes(cm, by)
  if (length(axes) == 0) {
    known <- index_names(cm)
    stop(sprintf("jaba: no parameter is read with the index `%s`.%s The indexes of this model: %s", by, did_you_mean(by, known),
      paste(known, collapse = ", ")), call. = FALSE)
  }
  level <- rep(NA_integer_, length(names))
  labels <- NULL
  for (v in names(axes)) {
    n <- length(cm$values[[v]])
    dims <- dim(cm$values[[v]]) %||% n
    at <- match(names, elem_names(v, n, cm))
    hit <- !is.na(at)
    level[hit] <- arrayInd(at[hit], dims)[, axes[[v]]]
    labels <- labels %||% cm$labels[[v]][[axes[[v]]]]
  }
  if (all(is.na(level))) {
    stop(sprintf("jaba: none of the tested parameters is read with the index `%s`. It belongs to %s", by, paste(names(axes), collapse = ", ")),
      call. = FALSE)
  }
  k <- sort(unique(level[!is.na(level)]))
  plain <- is.null(labels) || all(grepl("^[0-9]+$", labels))
  stats::setNames(lapply(k, \(i) which(level %in% i)), if (plain) paste(by, if (is.null(labels)) k else labels[k]) else labels[k])
}
