# ECM 的起始值 --------------------------------------------------------------------------
#
# 多群組或縱貫資料的部分給分模型，各群的能力差很多，靠共同題目一群一群連起來。從難度全是 0 出發，
# EM 每一步只把資訊傳到相鄰的群，要走幾千步。條件概似不需要能力的分配，所以先用它得到難度：
#   1. CML 給難度的相對位置（斜率是要估的參數時當成 1）
#   2. 每個人的能力取平坦先驗下的事後平均，只看作答型態與總分。能力先驗平均是常數的那些人決定原點
#   3. 難度固定，先估先驗的參數（各群平均、變異），再交給 ECM 一起估

#' Starting values from the conditional likelihood
#'
#' For a partial credit or Rasch-type model whose ability prior has estimated
#' parameters (group means and variances, a latent regression), starting ECM
#' from zero difficulties can take thousands of iterations, because the groups
#' are linked only through their common items. `cond_start()` first estimates
#' the difficulties by conditional maximum likelihood, which needs no ability
#' distribution, sets the origin from the persons whose prior mean is fixed,
#' and then estimates the parameters of the ability prior with the
#' difficulties held. An estimated slope counts as 1 in the first step.
#'
#' For other models with a `quadrature()` variable, the intercepts and the residual
#' standard deviations start from the data: with the integrated variables at
#' their prior means, an intercept of normal rows starts at the mean of its rows
#' and an intercept of logit rows at the logit of the proportion.
#'
#' A coefficient of a random effect that would start at 0 (a loading, or `su` in
#' `mu + su * z`) starts at a value above 0 instead: at 0 the objective has no
#' slope in that coefficient, so ECM could not leave it. Coefficients of random effects and
#' standard deviations that are more than 30 times too large or too small for the
#' data start at the size that the data suggest. The other values are those in
#' `cm$values`.
#'
#' [cond_ecm()] calls it when `init` is not given. It then also looks at the sign of
#' the coefficients of a `quadrature()` variable that may be negative (`lam` in
#' `xi + lam * theta[person]`). When other slopes are held above 0
#' (`a ~ lognormal(0, 0.5)`), the two signs are not mirror images, and from the
#' wrong side ECM can stop at a much lower maximum. The objective at the starting
#' values decides. It compares all changes of one sign, and with 12 or fewer
#' coefficients also of two signs together, and takes the best one until no
#' change makes the objective higher. The highest start does not always lead to the highest
#' maximum. So ECM also runs from the best two of the other signs whose starting objective is
#' less than 4 lower, and keeps the highest result. With more data the signs usually differ by much
#' more than 4, and there is no extra run. This does not prove that no higher maximum
#' exists: [cond_check_ecm()] tries other starts. The sign
#' of coefficients in `init`, `bounds` or the `inits` of [cond_model()] is not changed.
#'
#' For Gibbs sampling pass the
#' result as `init`.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param collapse Group persons with the same posterior, as in [cond_ecm()].
#' @return Starting values in the form of `cm$values`; `cm$values` itself when
#'   the model has no such parameters.
#' @noRd
cond_start <- function(cm, plan = cond_plan(cm), collapse = TRUE) {
  first <- if (is.null(cm$cml)) tryCatch(start_scale(cm, plan), error = function(e) NULL)
  if (!is.null(first)) cm$values <- first
  out <- tryCatch(keep_seed(start_cml(cm, plan, collapse)), error = function(e) NULL)
  out <- out %||% tryCatch(start_data(cm, plan), error = function(e) NULL)
  start_classes(cm, plan, out %||% cm$values)
}

# 類別的參數（p[item, z[person]] 的 p）從各類相同的值出發時，每個人屬於各類的機率都一樣，EM 永遠停在那裡。
# 哪一軸是類別看式子的索引。各類在無界尺度上排開，從低到高，再加一點隨元素變化的差別。使用者給了起始值的不動
start_classes <- function(cm, plan, values) {
  at <- list()
  walk <- function(e) {
    if (!is.call(e)) return()
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]])) for (j in seq_along(e)[-(1:2)]) {
      if (!identical(e[[j]], quote(expr = )) && any(all.vars(e[[j]]) %in% cm$latent$sum)) at[[as.character(e[[2]])]] <<- j - 2L
    }
    for (p in as.list(e)[-1]) if (!missing(p)) walk(p)
  }
  for (d in cm$ir$decls) walk(d$rhs)
  units <- param_units(cm, plan, values)
  for (v in setdiff(intersect(names(at), cm$est_vars), c(names(cm$source$inits), names(cm$ordered)))) {
    b <- plan[[v]]
    if (!b$update %in% grid_updates || length(b$mvn_children) > 0) next
    x <- values[[v]]
    dims <- dim(x) %||% length(x)
    where <- arrayInd(seq_along(x), dims)
    class <- where[, at[[v]]]
    K <- dims[at[[v]]]
    cell <- apply(where[, -at[[v]], drop = FALSE], 1, paste, collapse = ",")
    if (K < 2 || any(tapply(as.vector(x), cell, \(y) diff(range(y))) > 1e-8)) next
    # 尺度參數（下界是 0、沒有上界）各類差一點就好
    far <- if (identical(as.numeric(b$support), c(0, Inf))) 0.2 else 1
    # 各類從低到高排開，再照題目的順序稍微傾斜。和 pyjaba 的起點相同
    place <- match(cell, unique(cell))
    tilt <- if (max(place) > 1L) 2 * (place - 1) / (max(place) - 1) - 1 else 0
    move <- far * (0.75 * (2 * class - K - 1) / (K - 1) + 0.15 * tilt)
    size <- if (all(sup_open(b$support))) rep_len(units[[v]] %||% 1, length(x)) else 1
    values[[v]][] <- from_free(to_free(as.vector(x), b$support) + move * size, b$support)
  }
  enforce_fixed(cm, values)
}

# 截距與殘差變異數從資料開始：積分變數放在先驗平均，截距取使期望目標最大的值（常態的列是平均，logit 的列是
# 答對率的 logit），再由殘差估標準差。從 0 出發時，資料的平均離 0 很遠的話（log 時間約 4），
# EM 要先讓潛在變數吸收平均，再一步一步還給截距，格點也要跟著移動幾十次
start_data <- function(cm, plan, n_pass = 5) {
  latent <- cm$latent$quadrature
  if (length(latent) == 0 || length(cm$latent$sum) > 0 || !is.null(cm$cml)) return(NULL)
  observed <- user_data_decls(cm)
  setup <- list(latent = NULL, weighted_decls = integer(), use_prior = TRUE)
  usable <- function(b, updates) {
    ok <- b$update %in% updates && !b$var %in% c(latent, names(cm$ordered)) && length(b$children) > 0 && length(b$mvn_children) == 0
    ok && all(child_decls(b) %in% observed) && !any(vapply(b$children, \(ch) isTRUE(ch$dynamic) || isTRUE(ch$multi), logical(1)))
  }
  gauss <- \(k) identical(cm$families[[k]]$type, "gauss")
  # 截距：線性預測式對它的係數不含積分變數（斜率的係數含有，不算），而且它自己在模型的線性部分裡
  shift <- Filter(\(b) usable(b, c("normal", "mh")) && all(is.infinite(b$support)) && all(vapply(child_decls(b), \(k) {
    lf <- jaba.graph::ir_linear_form(cm$families[[k]]$eta, b$var, env = cm$input_env)
    lf$ok && lf$single_elem && !any(latent %in% all.vars(lf$c1))
  }, logical(1))), plan)
  # 尺度：只出現在常態列的標準差裡
  scale <- Filter(\(b) usable(b, c("gamma", "invgamma", "mh")) && identical(b$support, c(0, Inf)) && is.null(b$unit) &&
    all(vapply(child_decls(b), \(k) gauss(k) && !b$var %in% all.vars(cm$families[[k]]$eta), logical(1))), plan)
  # 其他分配（Poisson、Weibull、gamma）的截距與共變數係數：先當成沒有隨機效應估幾步
  loads <- param_sizes(cm)$loads
  rate <- Filter(\(b) usable(b, "mh") && all(is.infinite(b$support)) && !any(loads[[b$var]]) &&
    all(vapply(child_decls(b), \(k) cm$ir$decls[[k]]$dist %in% c("dpois", "dgamma", "dweib", "dnegbin", "dexp"), logical(1))), plan)
  rate <- with_units(rate, param_units(cm, plan, cm$values))
  # t、logistic、非對稱 Laplace 的位置參數：同樣先當成沒有隨機效應。差分的步長用 0.1 個單位，尖點就被磨平
  heavy <- \(k) !is.null(location_scale[[cm$ir$decls[[k]]$dist]]) && !gauss(k)
  place <- Filter(\(b) usable(b, c("normal", "mh", "ald")) && all(is.infinite(b$support)) && is.null(b$unit) && !any(loads[[b$var]]) &&
    all(vapply(child_decls(b), \(k) heavy(k) && b$var %in% all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[k]])[[location_scale[[cm$ir$decls[[k]]$dist]][1]]]),
      logical(1))), plan)
  place <- with_units(place, param_units(cm, plan, cm$values))
  shift <- shift[setdiff(names(shift), names(place))]
  # 積分變數的先驗平均裡的參數（u ~ normal(mu, su)）：每個單位先取資料自己的估計，平均再對它們取最大
  means <- Filter(\(v) {
    lb <- plan[[v]]
    prior <- cm$ir$decls[[lb$prior_decl]]
    lb$update == "normal" && prior$dist == "dnorm" && !prior$truncated && length(lb$mvn_children) == 0 && all(vapply(child_decls(lb), gauss, logical(1)))
  }, latent)
  center <- lapply(means, \(v) Filter(\(b) b$update %in% c("normal", "mh") && all(is.infinite(b$support)) && !b$var %in% names(cm$ordered) && length(b$mvn_children) == 0 &&
    identical(as.integer(child_decls(b)), as.integer(plan[[v]]$prior_decl)) &&
    b$var %in% all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[plan[[v]]$prior_decl]])$mean), plan))
  means <- means[lengths(center) > 0]
  center <- center[lengths(center) > 0]
  if (length(shift) + length(scale) + length(rate) + length(place) + length(means) == 0) return(NULL)
  values <- cm$values
  # 平坦先驗的參數沒有條件常態可以用，走牛頓步
  units <- param_units(cm, plan, cm$values)
  climb <- \(b) as.numeric(cm_newton(cm, setup, with_units(list(b), units)[[1]], values, NULL, n_steps = 20)[[b$var]])
  for (pass in seq_len(n_pass)) {
    old <- values
    for (b in shift) {
      if (b$update == "mh") {
        x <- climb(b)
        values[[b$var]][is.finite(x)] <- x[is.finite(x)]
        values <- enforce_fixed(cm, values)
        next
      }
      data <- cm_normal(cm, setup, b, values, NULL, with_prior = FALSE, part_only = TRUE)
      if (!is.null(data$Q)) next
      x <- as.numeric(cm_normal(cm, setup, b, values, NULL)[[b$var]])
      use <- data$prec > 0 & is.finite(x)
      values[[b$var]][use] <- x[use]
      values <- enforce_fixed(cm, values)
    }
    for (i in seq_along(means)) {
      v <- means[i]
      k <- plan[[v]]$prior_decl
      data <- cm_normal(cm, setup, plan[[v]], values, NULL, with_prior = FALSE, part_only = TRUE)
      if (!is.null(data$Q)) next
      own <- data$num / data$prec
      use <- data$prec > 0 & is.finite(own)
      values[[v]][use] <- own[use]
      for (b in center[[i]]) {
        x <- if (b$update == "mh") climb(b) else as.numeric(cm_normal(cm, setup, b, values, NULL, with_prior = FALSE)[[b$var]])
        values[[b$var]][is.finite(x)] <- x[is.finite(x)]
        values <- enforce_fixed(cm, values)
      }
      values[[v]][cm$elem_of_row[[k]]] <- decl_args(cm, k, values)$mean
      values <- enforce_fixed(cm, values)
    }
    for (b in scale) {
      new <- if (b$update == "mh") cm_newton(cm, setup, b, values, NULL, n_steps = 10) else cm_gamma(cm, setup, b, values, NULL)
      x <- as.numeric(new[[b$var]])
      use <- is.finite(x) & x > 0
      values[[b$var]][use] <- x[use]
      values <- enforce_fixed(cm, values)
    }
    if (length(place) > 0) for (it in 1:10) {
      last <- values
      for (b in place) values <- enforce_fixed(cm, cm_newton(cm, setup, b, values, NULL, n_steps = 2, h = 0.1))
      if (max(abs(unlist(lapply(place, \(b) elem_to_free(b, values[[b$var]]) - elem_to_free(b, last[[b$var]]))))) < 0.05) break
    }
    if (length(rate) > 0) for (it in 1:20) {
      last <- values
      for (b in rate) values <- enforce_fixed(cm, cm_newton(cm, setup, b, values, NULL, n_steps = 2))
      moved <- unlist(lapply(rate, \(b) abs(elem_to_free(b, values[[b$var]]) - elem_to_free(b, last[[b$var]]))))
      if (max(moved) < 0.1) break
    }
    if (max(abs(unlist(values[names(c(shift, scale))]) - unlist(old[names(c(shift, scale))])), 0) < 1e-3) break
  }
  if (all(is.finite(unlist(values[cm$est_vars])))) values
}

# 隨機效應的係數（lam * theta[person] 的 lam）從正的值出發。別的斜率限定是正的（a ~ lognormal()）時，theta 的方向已經定了，
# lam 的正負不能靠 theta 變號來換：ECM 從錯的一邊走不過 0（那裡 theta 解釋不了任何一種資料，標準差縮到 0），停在一個真的、
# 但是低很多的極大點。所以先在起始值上算兩邊的目標函數，取高的那一邊。
# 所有係數一起變號時一樣高的是鏡像（沒有別的東西定方向），ECM 走得過 0，起始值不動。
# 不是鏡像時：
#   1. 其他的都放在 0，每個元素單獨比正負（theta 的方向由別的列決定時，這一步不受其他元素的符號影響，多長的向量都可以）
#   2. 從最高的一組出發，比過所有「只換一個」的，取最高的，直到沒有更高的；再比兩個一起換的
# 不能看到比較高的就接受：兩個共變數一正一負時，換錯的那個也會高一點點
# 起點最高的不一定終點最高：和最高的差 rival_within 以內的另外幾組放在屬性 rivals，擬合之後也各跑一次（higher_rival()）
start_signs <- function(cm, plan, setup, init, skip = character(), max_pairs = 66, max_rivals = 2) {
  if (is.null(setup$latent) || isTRUE(setup$discrete) || isTRUE(setup$kinks)) return(init)
  on <- param_sizes(cm)$saddle
  open <- \(v) !is.null(plan[[v]]) && all(is.infinite(plan[[v]]$support)) && !v %in% c(names(cm$ordered), cm$latent$laplace)
  at <- lapply(stats::setNames(nm = Filter(open, setdiff(setup$params, skip))), \(v) which(on[[v]] & free_mask(cm, v, length(init[[v]])) & as.numeric(init[[v]]) != 0))
  at <- at[lengths(at) > 0]
  if (length(at) == 0) return(init)
  value <- function(v) {
    f <- tryCatch(ecm_objective(cm, place_nodes(cm, setup, v), v)$value, error = function(e) NA_real_)
    if (is.finite(f)) f else -Inf
  }
  top <- value(init)
  if (!is.finite(top)) return(init)
  slack <- 1e-6 * (1 + abs(top))
  # 積分變數先驗平均裡的係數也要一起變號
  means <- unlist(lapply(setdiff(cm$latent$quadrature, cm$latent$sum), \(v) all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[plan[[v]]$prior_decl]])$mean)))
  mirror <- init
  for (v in union(names(at), Filter(open, intersect(means, setup$params)))) mirror[[v]][] <- -mirror[[v]]
  if (abs(value(enforce_fixed(cm, mirror)) - top) <= slack) return(init)
  # 一組正負號是 1、-1（或 0）的向量，每個元素一個
  var <- rep(names(at), lengths(at))
  elem <- unlist(at, use.names = FALSE)
  n <- length(elem)
  with_signs <- function(s) {
    values <- init
    for (i in seq_len(n)) values[[var[i]]][elem[i]] <- s[i] * values[[var[i]]][elem[i]]
    values
  }
  now <- rep(1, n)
  # 比過的每一組，最後挑出和最高的差不多的
  seen <- list(signs = list(now), value = top)
  try_all <- function(signs) {
    f <- vapply(signs, \(s) value(with_signs(s)), numeric(1))
    seen <<- list(signs = c(seen$signs, signs), value = c(seen$value, f))
    better <- length(f) > 0 && max(f) > top + slack
    if (better) {
      now <<- signs[[which.max(f)]]
      top <<- max(f)
    }
    better
  }
  alone <- vapply(seq_len(n), \(i) {
    f <- vapply(c(1, -1), \(s) value(with_signs(replace(numeric(n), i, s))), numeric(1))
    if (isTRUE(f[2] > f[1] + slack)) -1 else 1
  }, numeric(1))
  whole <- lapply(unique(var[duplicated(var)]), \(v) ifelse(var == v, -1, 1))
  try_all(c(if (n > 1) list(alone), whole))
  pairs <- if (n > 1 && choose(n, 2) <= max_pairs) utils::combn(n, 2, simplify = FALSE)
  turn <- \(e) replace(now, e, -now[e])
  while (try_all(lapply(seq_len(n), turn)) || try_all(lapply(pairs, turn))) NULL
  out <- with_signs(now)
  # 一樣高的是鏡像，結果也一樣
  close <- order(-seen$value)
  close <- close[seen$value[close] > top - rival_within & seen$value[close] < top - slack]
  close <- close[c(TRUE, -diff(seen$value[close]) > slack)[seq_along(close)]]
  if (length(close) == 0) return(out)
  # 只有先驗不一樣（資料沒有用到的元素，像固定成 1 的負荷）的不必跑
  setup$other_decls <- Filter(\(k) !cm$ir$decls[[k]]$target %in% cm$est_vars, setup$other_decls)
  data <- value(out)
  rivals <- list()
  for (s in seen$signs[close]) {
    if (length(rivals) == max_rivals) break
    start <- with_signs(s)
    if (abs(value(start) - data) > slack) rivals <- c(rivals, list(start))
  }
  if (length(rivals) > 0) attr(out, "rivals") <- rivals
  out
}

start_cml <- function(cm, plan, collapse = TRUE) {
  latent <- cm$latent$quadrature
  if (length(latent) != 1 || length(cm$latent$sum) > 0 || !is.null(cm$cml)) return(NULL)
  lb <- plan[[latent]]
  if (!varying_normal_prior(cm, lb)) return(NULL)
  cml <- cml_setup(cm, latent, any_slope = TRUE)
  cm1 <- cm
  cm1$cml <- cml
  free <- lapply(cml$item_vars, \(v) free_mask(cm, v, length(cm$values[[v]])))
  names(free) <- cml$item_vars
  # 只處理難度直接以加法進入、支撐是整條實數線的情況
  if (!all(sup_open(do.call(rbind, cml$support)))) return(NULL)
  sizes <- vapply(free, sum, numeric(1))
  unpack <- function(u) {
    values <- cm$values
    at <- 0
    for (v in cml$item_vars) {
      values[[v]][free[[v]]] <- u[at + seq_len(sizes[[v]])]
      at <- at + sizes[[v]]
    }
    values
  }
  u <- unlist(lapply(cml$item_vars, \(v) cm$values[[v]][free[[v]]]))
  f <- function(u) cml_loglik(cml, unpack(u))
  # 條件概似只決定相對位置，也可能有步驟沒有人通過：加很小的對角線
  fit <- cml_newton(cm1, u, unpack, f, "ml", 30, ridge0 = 1e-6)
  if (is.null(fit) || !all(is.finite(fit$u))) return(NULL)
  values <- unpack(pmax(pmin(fit$u, 15), -15))

  # 原點：整組難度能不能一起平移
  delta <- cml_delta(cml, values)
  th <- score_eap(cml, delta)
  a <- decl_args(cm, lb$prior_decl, cm$values)
  n <- length(th)
  mean0 <- numeric(n)
  mean0[cm$elem_of_row[[lb$prior_decl]]] <- rep_len(a$mean, cm$ir$decls[[lb$prior_decl]]$n_rows)
  same <- logical(n)
  same[cm$elem_of_row[[lb$prior_decl]]] <- !rows_with_unknowns(cm, lb$prior_decl, "mean")
  ref <- if (any(same & is.finite(th))) same & is.finite(th) else is.finite(th)
  shift <- mean(th[ref] - mean0[ref])
  if (all(unlist(free))) {
    for (v in cml$item_vars) {
      moved <- values
      moved[[v]][] <- moved[[v]] - shift
      if (max(abs(cml_delta(cml, moved) - (delta - shift))) < 1e-8) {
        values <- moved
        th <- th - shift
        break
      }
    }
  }
  values[[latent]][is.finite(th)] <- th[is.finite(th)]

  # 難度（與斜率）固定，只估能力先驗讀到的參數。固定的平均先放開，估完再整組平移回來
  px <- location_relax(cm, plan)
  cm2 <- px$cm %||% cm
  plan2 <- px$plan %||% plan
  setup <- ecm_setup(cm2, plan2, "ml", NULL)
  prior_vars <- unique(unlist(lapply(jaba.graph::ir_dist_args(cm$ir$decls[[lb$prior_decl]]), all.vars)))
  setup$params <- intersect(setup$params, prior_vars)
  setup$adaptive <- TRUE
  col <- if (isTRUE(collapse)) collapse_setup(cm2, plan2, setup)
  if (is.null(col)) col <- list(cm = cm2, plan = plan2, setup = setup)
  fit <- ecm_phases(col$cm, col$plan, col$setup, values, adapt_setup_numeric, 3, 50, 1e-2, TRUE, FALSE, 1, still = 0.02)
  if (is.null(px)) fit$values else px$back(fit$values)
}

# 參數擴展（PX-EM，Liu、Rubin 與 Wu，1998）的位置版：能力先驗的平均裡有一個元素用 fix() 固定時，
# 能力、難度、所有平均一起平移不改變概似，但固定住那個元素後 EM 沿這個方向每步只走一點點。
# 所以 ML 先在放開固定的模型上跑，收斂後平移回固定值。回傳放開後的模型、計畫，以及平移的函數。
# 平移不改變概似從式子看（R/invariance.R），看不出來就回傳 NULL
#
# 檢查與放開後的計畫都要走過所有的列，而 cond_start() 與 cond_ecm() 各用一次，所以記住上次的結果
location_relax <- function(cm, plan) {
  key <- list(plan = plan, fixed = cm$fixed, values = cm$values)
  hit <- cm$memo$relax
  if (!is.null(hit) && identical(hit$key, key)) return(hit$out)
  out <- location_relax_impl(cm, plan)
  if (!is.null(cm$memo)) cm$memo$relax <- list(key = key, out = out)
  out
}

location_relax_impl <- function(cm, plan) {
  latent <- cm$latent$quadrature
  if (length(latent) != 1 || length(cm$latent$sum) > 0) return(NULL)
  lb <- plan[[latent]]
  prior <- cm$ir$decls[[lb$prior_decl]]
  if (is.null(lb) || prior$dist != "dnorm" || prior$truncated) return(NULL)
  mean_vars <- intersect(all.vars(jaba.graph::ir_dist_args(prior)$mean), names(cm$fixed))
  if (length(mean_vars) != 1) return(NULL)
  mu <- mean_vars
  at <- which(!free_mask(cm, mu, length(cm$values[[mu]])))
  if (length(at) != 1 || mu %in% names(cm$ordered)) return(NULL)
  children <- vapply(lb$children, `[[`, integer(1), "decl")
  decls <- cm$ir$decls
  # 能力先驗的平均跟著 mu 平移，標準差不變
  args <- jaba.graph::ir_dist_args(prior)
  if (!mean_follows(cm, args$mean, mu) || reads_any(args$sd, mu)) return(NULL)
  observed <- which(vapply(decls, \(d) d$type == "stoch" && !d$target %in% cm$est_vars, logical(1)))
  item_vars <- setdiff(intersect(unlist(lapply(children, \(k) lapply(jaba.graph::ir_dist_args(decls[[k]]), all.vars))), cm$est_vars),
    c(latent, mu))
  for (v in item_vars) {
    if (v %in% names(cm$fixed) || v %in% names(cm$ordered) || !all(sup_open(plan[[v]]$support)) || reads_any(args$mean, v) || reads_any(args$sd, v)) next
    for (sign in c(1, -1)) {
      move <- list(type = "shift", t = latent, coef = stats::setNames(list(1, sign), c(mu, v)))
      if (!all(vapply(observed, \(k) decl_invariant(cm, move, k), logical(1)))) next
      cm2 <- cm
      cm2$fixed[[mu]] <- NULL
      target <- cm$values[[mu]][at]
      return(list(cm = cm2, plan = cond_plan(cm2), back = \(values) {
        out <- apply_move(move, values, target - values[[mu]][at])
        out[[mu]][at] <- target
        out
      }))
    }
  }
  NULL
}

# 宣告 k 的每一列：引數 arg 讀不讀得到還沒固定的未知數。看讀取表，不代值
rows_with_unknowns <- function(cm, k, arg) {
  out <- logical(cm$ir$decls[[k]]$n_rows)
  for (w in intersect(all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[k]])[[arg]]), cm$est_vars)) {
    r <- var_reads(cm, w)
    r <- r[cm$ir$row_decl[r$row] == k & free_mask(cm, w, length(cm$values[[w]]))[r$elem], ]
    out[r$row - cm$ir$gid0[k]] <- TRUE
  }
  out
}

# 每個人在平坦（標準差 5 的常態）先驗下的能力事後平均。Rasch 家族只看作答型態與總分
score_eap <- function(cml, delta, grid = seq(-15, 15, by = 0.25)) {
  tau <- cbind(0, t(apply(delta, 1, cumsum)))
  if (cml$L == 1) tau <- cbind(0, delta)
  logden <- vapply(grid, \(t) {
    z <- sweep(-tau, 2, t * (0:cml$L), "+")
    m <- do.call(pmax, as.data.frame(z))
    m + log(rowSums(exp(z - m)))
  }, numeric(cml$J))
  logden <- matrix(logden, cml$J)
  out <- rep(NA_real_, length(cml$person_score))
  for (g in seq_along(cml$patterns)) {
    who <- which(cml$person_pattern == g)
    r <- cml$person_score[who]
    base <- -colSums(logden[cml$patterns[[g]] + 1, , drop = FALSE]) + stats::dnorm(grid, 0, 5, log = TRUE)
    for (s in unique(r)) {
      lp <- base + s * grid
      w <- exp(lp - max(lp))
      out[who[r == s]] <- sum(w * grid) / sum(w)
    }
  }
  out
}
