# cond_cavi() 的框架：模型整理成乘積之和、動差、每一列的下界、每個區塊的更新 --------------------------
#
# 未知數分兩種：
#   參數區塊    q 有名字的分配：常態、反 Gamma（變異數）、Beta、Dirichlet
#   節點變數    q 是節點上的權重，形式不限：quadrature() 的變數（節點跟著每個人走）與離散變數（節點是每個值）
# 一起積掉的節點變數是一組（E$groups），一個單位（人）一列權重。沒有標記的離散變數各自一組，
# collapse = FALSE 時標記過的也是。一列資料讀到好幾組時，欄是這幾組節點的乘積。
#
# 給定節點，預測式要是參數的乘積之和，所以只用到每個元素的平均與二階動差（變異數用 E[1 / v] 與 E[log v]，
# 機率用 E[log p]）。讀到節點變數的部分可以是任何式子：係數、索引、常態列的已知標準差，在每個節點上算好。

cavi_stop <- function(...) stop("jaba: cond_cavi() ", ..., call. = FALSE)

cavi_other <- "Use cond_ecm() or cond_gibbs()"

cavi_setup <- function(cm, plan, collapse, n_nodes) {
  if (!is.null(cm$cml)) cavi_stop("does not work with conditional likelihood (cml). ", cavi_other)
  if (length(attr(plan, "cut")) > 0) cavi_stop("has no lower bound for a plan with `cut`. Use cond_gibbs(cm, plan)")
  marked <- intersect(c(cm$latent$quadrature, cm$latent$sum), cm$est_vars)
  if (isTRUE(collapse) && length(marked) == 0) {
    cavi_stop("with collapse = TRUE needs a variable marked quadrature() or enumerate(), and this model has none. Leave `collapse` out")
  }
  main <- if (isFALSE(collapse)) character() else marked
  discrete <- Filter(\(v) plan[[v]]$update %in% c("discrete", "discrete_joint"), cm$est_vars)
  free <- lapply(stats::setNames(nm = cm$est_vars), \(v) free_mask(cm, v, length(cm$values[[v]])))
  sets <- c(as.list(setdiff(discrete, main)), if (length(main) > 0) list(main))
  nodes <- as.character(unlist(sets))
  unknown <- Filter(\(v) any(free[[v]]) || v %in% nodes, cm$est_vars)
  E <- list(cm = cm, plan = plan, collapsed = length(main) > 0, free = free, unknown = unknown, nodes = nodes,
    params = setdiff(unknown, nodes), blocks = list(), groups = lapply(sets, \(s) cavi_group(cm, plan, s, n_nodes)))
  if (!is.null(n_nodes) && !any(vapply(E$groups, \(G) length(G$cont) > 0, logical(1)))) {
    message("jaba: `n_nodes` has no effect here: no quadrature() variable is integrated on nodes")
  }
  for (v in E$params) E$blocks[[v]] <- cavi_block(cm, plan[[v]], free[[v]], unknown)
  stoch <- which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1)))
  decls <- lapply(stoch, \(k) cavi_decl(E, k))
  E$constant <- sum(vapply(decls, \(D) if (is.numeric(D)) D else 0, numeric(1)))
  E$decls <- Filter(is.list, decls)
  # 每個區塊、每組節點由哪些宣告更新
  for (v in E$params) E$blocks[[v]]$from <- which(vapply(E$decls, \(D) v %in% c(D$vars, vapply(D$scales, `[[`, "", "var"), D$prob), logical(1)))
  for (g in seq_along(E$groups)) E$groups[[g]]$from <- which(vapply(E$decls, \(D) g %in% D$groups, logical(1)))
  E$pairs <- cavi_pairs(E)
  E$X <- lapply(E$groups, `[[`, "array")
  E$log_nodes <- lapply(E$groups, `[[`, "log_nodes")
  E$shape <- E$decls
  E$decls <- lapply(E$shape, \(D) if (cavi_has_moving(E, D)) D else cavi_bind(E, D, E$X))
  # 一個單位的每個類別都不可能
  for (g in seq_along(E$groups)) {
    own <- Filter(\(D) !is.null(D$cannot) && identical(as.integer(D$groups), g), E$decls)
    if (length(own) == 0) next
    no <- Reduce(`|`, lapply(own, \(D) sum_by_nodes(cavi_full(D$cannot, D) + 0, D$unit[[1]], E$groups[[g]]$n) > 0))
    if (any(rowSums(is.finite(E$log_nodes[[g]]) & !no) == 0)) {
      D <- own[[which.max(vapply(own, \(D) any(D$cannot > 0), logical(1)))]]
      cavi_impossible(D$target, D$held, cm)
    }
  }
  E
}

# 宣告 k 的機率讀到哪些整個由 fix() 固定的變數。其他分配的列沒有機率是 0 的問題
cavi_held_prob <- function(cm, k) {
  d <- cm$ir$decls[[k]]
  if (!d$dist %in% "dcat" && !identical(cm$families[[k]]$type, "prob")) return(character())
  intersect(all.vars(d$rhs), names(held_whole(cm)))
}

# 每一列在這些值之下機率是不是 0
cavi_cannot <- function(cm, k, values) {
  y <- decl_target(cm, k, values)
  if (cm$ir$decls[[k]]$dist == "dcat") {
    p <- cat_prob_matrix(cm, k, values)
    return(p[cbind(seq_along(y), y)] == 0)
  }
  p <- eval_decl(cm, k, cm$families[[k]]$prob, values)
  (p == 0 & y > 0) | (p == 1 & y < eval_decl(cm, k, cm$families[[k]]$size %||% 1, values))
}

# prob：機率讀到的固定變數。說的是真的有 0 或 1 的那一個
cavi_impossible <- function(target, prob, cm) {
  at_end <- Filter(\(v) any(cm$values[[v]] %in% c(0, 1)), prob)
  stop(sprintf("jaba: some rows of `%s` cannot happen with the values of `%s` that fix() holds at 0 or 1, so the lower bound is -Inf. Change these values",
    target, c(at_end, prob)[1]), call. = FALSE)
}

# 相乘的兩個常態區塊，而且都只出現在和別的參數相乘的項裡（負荷與沒有積掉的能力）：兩邊都是 0 是走不開的點。
# 自己也有一項的（截距、共同的難度）不會被另一邊拉到 0
cavi_pairs <- function(E) {
  terms <- unlist(lapply(E$decls, \(D) lapply(D$terms, \(t) list(vars = intersect(unique(D$vars[t]), E$params), own = D$own && length(D$vars) %in% t))), recursive = FALSE)
  alone <- unlist(lapply(terms, \(t) if (length(t$vars) == 1 && !t$own) t$vars))
  loose <- lapply(terms, \(t) setdiff(t$vars, alone))
  unique(unlist(lapply(loose, \(v) if (length(v) > 1) utils::combn(sort(v), 2, simplify = FALSE)), recursive = FALSE))
}

# 這個宣告讀到會移動的節點
cavi_has_moving <- function(E, D) any(vapply(E$groups[D$groups], \(G) length(G$cont) > 0, logical(1)))

# ---- 節點變數的一組 -------------------------------------------------------------------

# vars 是一起積掉的變數。array 是單位 × 節點 × 維度。連續的維度之後由 cavi_place() 放好
cavi_group <- function(cm, plan, vars, n_nodes) {
  discrete <- Filter(\(v) plan[[v]]$update %in% c("discrete", "discrete_joint"), vars)
  cont <- setdiff(vars, discrete)
  for (v in cont) {
    d <- cm$ir$decls[[plan[[v]]$prior_decl]]
    if (!d$dist %in% c("dnorm", "dmnorm") || d$truncated) {
      cavi_stop(sprintf("needs an untruncated normal() or multi_normal() prior for the quadrature() variable `%s`. ", v), cavi_other)
    }
    if (d$dist == "dmnorm" && expr_reads_free_est(cm, jaba.ir::ir_dist_args(d))) {
      cavi_stop(sprintf("needs a known mean and covariance matrix in the multi_normal() prior of `%s`. ", v), cavi_other)
    }
  }
  if (length(cont) > 0) check_node_names(n_nodes, cont)
  # 沒有標記的離散變數也在這裡列舉
  cm$latent$sum <- discrete
  inner <- if (length(cont) > 0) joint_latent_setup(cm, plan, cont, list(), n_nodes, adaptive = TRUE)
  setup <- if (length(discrete) == 0) inner else joint_latent_setup(cm, plan, vars, list(), inner$n_nodes, adaptive = TRUE)
  check_unit_rows(cm, setup)
  check_jumps(cm, setup$weighted_decls, cont)
  # 節點的先驗密度由宣告自己算
  if (!is.null(inner)) inner$prior_known <- FALSE
  n <- setup$n_units
  levels <- unlist(lapply(setup$parts[discrete], \(p) rep(list(p$levels), length(p$cols))), recursive = FALSE)
  states <- if (length(discrete) > 0) as.matrix(expand.grid(unname(levels))) else matrix(0, 1, 0)
  at <- as.integer(unlist(lapply(setup$parts[discrete], `[[`, "cols")))
  G <- list(vars = vars, setup = setup, inner = inner, n = n, dims = length(unlist(lapply(setup$parts, `[[`, "cols"))), states = states,
    disc = at, cont = as.integer(unlist(lapply(setup$parts[cont], `[[`, "cols"))), kinks = isTRUE(inner$kinks))
  G$wide <- length(G$cont) %in% 1:2 && !G$kinks && !all(vapply(setup$weighted_decls, \(k) cavi_concave(cm, k, cont), logical(1)))
  if (length(cont) == 0) {
    G$array <- array(rep(states[, order(at), drop = FALSE], each = n), c(n, nrow(states), G$dims))
    G$log_nodes <- cavi_known_class(cm, G, matrix(0, n, nrow(states)), G$array)
  }
  G
}

# 給定其他參數，這個宣告的對數密度對連續的節點變數是凹的（一定只有一個高點）：常態、logit、probit 列，預測式是它們的一次式。
# theta^2 或 Student t 的列可以有兩個高點
cavi_concave <- function(cm, k, cont) {
  d <- cm$ir$decls[[k]]
  a <- jaba.ir::ir_dist_args(d)
  if (!any(c(d$target, unlist(lapply(a, all.vars))) %in% cont)) return(TRUE)
  if (d$target %in% cont) return(d$dist == "dmnorm" || (affine_in(a$mean, cont) && !any(all.vars(a$sd) %in% cont)))
  fam <- cm$families[[k]]
  fam$type %in% c("gauss", "logit", "probit") && affine_in(fam$eta, cont) && !any(c(all.vars(fam$scale), all.vars(fam$size)) %in% cont)
}

# fix() 固定的類別：其他的節點不可能
cavi_known_class <- function(cm, G, log_nodes, X) {
  for (v in G$vars) {
    fixed <- cm$fixed[[v]]
    if (is.null(fixed)) next
    p <- G$setup$parts[[v]]
    if (!p$discrete) cavi_stop(sprintf("cannot hold some elements of the quadrature() variable `%s` with fix(). ", v), cavi_other)
    known <- matrix(as.vector(fixed)[p$unit_elems], G$n)
    for (j in seq_along(p$cols)) log_nodes[!is.na(known[, j]) & X[, , p$cols[j]] != known[, j]] <- -Inf
  }
  log_nodes
}

# ---- 參數區塊 ------------------------------------------------------------------------

# 一個區塊的 q 的形式與先驗
cavi_block <- function(cm, b, free, unknown) {
  v <- b$var
  d <- cm$ir$decls[[b$prior_decl]]
  no <- function(why, instead = cavi_other) cavi_stop(sprintf("has no closed form for `%s`: %s. ", v, why), instead)
  if (!is.null(cm$ordered[[v]])) no("it is ordered()")
  constant <- !any(unlist(lapply(jaba.ir::ir_dist_args(d), all.vars)) %in% unknown)
  at <- cm$elem_of_row[[b$prior_decl]]
  n <- length(free)
  if (d$dist == "dnorm") {
    if (d$truncated && !constant) no("its prior is truncated and has unknown parameters")
    bounds <- decl_bounds(cm, b$prior_decl, cm$values)
    return(list(var = v, form = "normal", free = free, lower = replace(rep(-Inf, n), at, bounds$lower), upper = replace(rep(Inf, n), at, bounds$upper)))
  }
  form <- switch(d$dist, d_half_t_var = , dinvgamma = "variance", d_half_t = "sd", dgamma = "precision", dbeta = "beta", ddirch = "dirichlet", NA)
  if (is.na(form)) {
    no("the prior is not normal(), inv_gamma(), gamma(), half_t(), half_t_var(), beta() or dirichlet()",
      "For a standard deviation write half_t(3, scale). Otherwise use cond_ecm() or cond_gibbs()")
  }
  if (d$truncated) no("its prior is truncated")
  if (!constant) no("its prior has unknown parameters")
  # 固定的元素沒有先驗列：放 1，不進下界
  put <- \(x) replace(rep(1, n), at, x)
  out <- list(var = v, form = form, free = free, at = as.numeric(cm$values[[v]]))
  if (form == "dirichlet") {
    # 每個元素屬於哪個機率向量，固定的放在一起
    rows <- ddirch_rows(cm, b$prior_decl)
    row <- rep(length(rows) + 1L, n)
    for (r in seq_along(rows)) row[rows[[r]]] <- r
    return(c(out, list(alpha0 = ifelse(free, ddirch_alpha(cm, b$prior_decl, cm$values), 1), row = row)))
  }
  a <- decl_args(cm, b$prior_decl, cm$values)
  c(out, switch(d$dist,
    d_half_t = , d_half_t_var = list(prior = "half_t", df = put(a$df), scale0 = put(a$scale)),
    dinvgamma = list(prior = "inv_gamma", shape0 = put(a$shape), scale0 = put(1 / a$rate)),
    dgamma = list(prior = "inv_gamma", shape0 = put(a$shape), scale0 = put(1 / a$scale)),
    dbeta = list(shape10 = put(a$shape1), shape20 = put(a$shape2))))
}

# ---- 宣告 ---------------------------------------------------------------------------

# 一個宣告。不讀任何未知數的只給一個數（對數密度的和）。type：
#   gauss、logit、probit  常態列是殘差（y - 平均），其他是線性預測式，都寫成乘積之和（terms、coef）
#   beta、dirichlet       沒有連結函數的機率列、類別列：讀機率的哪個元素
#   known                 只讀節點變數：在每個節點上直接算對數密度，任何分配都可以
# dyn 是跟著節點變數變的式子，cavi_bind() 在節點上算好放進來
cavi_decl <- function(E, k) {
  cm <- E$cm
  d <- cm$ir$decls[[k]]
  own <- d$target %in% E$unknown
  reads <- intersect(all.vars(d$rhs), E$unknown)
  held <- cavi_held_prob(cm, k)
  if (!own && length(reads) == 0) {
    if (length(held) > 0 && any(cavi_cannot(cm, k, cm$values))) cavi_impossible(d$target, held, cm)
    return(sum(decl_loglik(cm, k, cm$values)))
  }
  form <- E$blocks[[d$target]]$form
  if (!is.null(form) && form != "normal") return(0)
  on_target <- d$target %in% E$nodes
  par <- intersect(reads, E$params)
  fam <- cm$families[[k]]
  if (own && d$dist == "dnorm") {
    a <- jaba.ir::ir_dist_args(d)
    fam <- list(type = "gauss", eta = a$mean, scale = a$sd, log_response = FALSE)
  }
  D <- list(k = k, target = d$target, n = d$n_rows, own = own, vars = character(), scales = list(), dyn = list())
  D$groups <- which(vapply(E$groups, \(G) any(c(reads, if (on_target) d$target) %in% G$vars), logical(1)))
  D$unit <- lapply(E$groups[D$groups], \(G) G$setup$row_unit[[as.character(k)]])
  if (d$dist == "dcat" && length(par) > 0) return(cavi_class_rows(E, D, par))
  if (!fam$type %in% c("gauss", "logit", "probit") && length(par) == 0 && !(d$target %in% E$params)) {
    D$type <- "known"
    D$dyn$ll <- \(values) decl_loglik(cm, k, values)
    # 機率整個由 fix() 固定：哪些列在哪些節點上不可能發生
    if (length(held) > 0) {
      D$held <- held
      D$dyn$cannot <- \(values) cavi_cannot(cm, k, values)
    }
    return(D)
  }
  if (fam$type == "prob" && any(vapply(E$blocks[par], `[[`, "", "form") == "beta")) return(cavi_prob_rows(E, D, fam, par))
  if (d$dist == "dbin" && !fam$type %in% c("logit", "probit", "prob")) {
    cavi_stop(sprintf("has no closed form for binomial() rows with `probit =` (`%s`). Use `logit =`, or one bernoulli(probit = ) row per trial. ", d$target),
      cavi_other)
  }
  if (!fam$type %in% c("gauss", "logit", "probit")) {
    cavi_stop(sprintf(paste0("has no closed form for the rows of `%s`. They must be normal(), lognormal(), bernoulli(), binomial() with `logit =` or `p =`, or ",
      "categorical() with a dirichlet() vector. "), d$target), cavi_other)
  }
  terms <- cavi_terms(fam$eta, E, k)
  refs <- unique(unlist(lapply(terms, `[[`, "refs")))
  coef <- lapply(terms, `[[`, "coef")
  terms <- lapply(terms, \(x) match(x$refs, refs))
  vars <- vapply(refs, cavi_ref_var, character(1), USE.NAMES = FALSE)
  bad <- vars[vars %in% E$params & !vapply(vars, \(v) identical(E$blocks[[v]]$form, "normal"), logical(1))]
  if (length(bad) > 0) {
    what <- if (E$blocks[[bad[1]]]$form %in% c("beta", "dirichlet")) "a probability" else "a scale"
    cavi_stop(sprintf("has no closed form for `%s`: it is %s, and the mean of `%s` reads it. ", bad[1], what, d$target), cavi_other)
  }
  elem <- vector("list", length(refs))
  for (j in seq_along(refs)) {
    one <- cavi_rows_of(E, k, refs[j])
    if (is.function(one)) D$dyn[[paste0("elem", j)]] <- one else elem[[j]] <- one
  }
  # 係數
  each <- function(e) {
    if (is.function(e)) return(e)
    short <- length(all.vars(e)) == 0
    f <- \(values) if (short) as.numeric(eval_decl_short(cm, k, e, values)) else eval_decl(cm, k, e, values)
    if (any(all.vars(e) %in% E$nodes)) f else f(cm$values)
  }
  coef <- lapply(coef, each)
  if (fam$type == "gauss") {
    # 殘差 = 反應 - 平均
    coef <- lapply(coef, \(x) if (is.function(x)) \(values) -x(values) else -x)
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
  twice <- vars[duplicated(vars) & vars %in% E$params]
  if (length(twice) > 0) {
    cavi_stop(sprintf("has no closed form for `%s`: a row of `%s` reads two of its elements. ", twice[1], d$target),
      "Give each one its own name, like b0 + b1 * x, or use cond_ecm() or cond_gibbs()")
  }
  # 係數是 0 的項不必算
  keep <- vapply(coef, \(x) is.function(x) || any(x != 0), logical(1))
  for (t in which(vapply(coef, is.function, logical(1)))) {
    D$dyn[[paste0("coef", sum(keep[seq_len(t)]))]] <- coef[[t]]
    coef[[t]] <- NA_real_
  }
  D[c("type", "terms", "coef", "vars", "elem")] <- list(fam$type, terms[keep], coef[keep], vars, elem)
  D$place <- lapply(seq_along(vars), \(j) if (vars[j] %in% E$nodes) cavi_node_place(E, D, vars[j], elem[[j]]))
  if (fam$type == "gauss") {
    D <- cavi_scale(E, D, fam$scale)
    if (isTRUE(fam$log_response)) D$offset <- -log(decl_target(cm, k, cm$values))
    return(D)
  }
  D$dyn$response <- \(values) {
    y <- decl_target(cm, k, values)
    size <- eval_decl(cm, k, fam$size %||% 1, values)
    list(size = size, y = y, kappa = y - size / 2, offset = if (fam$type == "logit") lchoose(size, y) else 0 * y)
  }
  if (!on_target && !any(all.vars(fam$size %||% 1) %in% E$nodes)) {
    D[c("size", "y", "kappa", "offset")] <- D$dyn$response(cm$values)
    D$dyn$response <- NULL
  }
  D
}

# 沒有連結函數的 0/1 與次數：機率就是 beta() 變數的一個元素
cavi_prob_rows <- function(E, D, fam, par) {
  cm <- E$cm
  k <- D$k
  e <- cavi_plain(fam$prob)
  ref <- if (length(par) == 1) cavi_refs(e, par)
  if (length(ref) != 1 || !identical(ref, deparse1(e))) {
    cavi_stop(sprintf("has no closed form for `%s`: the probability of `%s` must be one element of it, like %s[item]. ", par[1], D$target, par[1]), cavi_other)
  }
  rows <- cavi_rows_of(E, k, ref)
  if (any(all.vars(fam$size) %in% E$params)) cavi_stop(sprintf("needs a known size in the binomial() rows of `%s`. ", D$target), cavi_other)
  f <- \(values) {
    y <- decl_target(cm, k, values)
    size <- eval_decl(cm, k, fam$size, values)
    list(elem = if (is.function(rows)) rows(values) else rows, y = y, size = size, offset = lchoose(size, y))
  }
  D$type <- "beta"
  D$prob <- par
  cavi_static(E, D, f, "response", c(all.vars(e), all.vars(fam$size)))
}

# 去掉括號、1 * x、x * 1、x / 1 與 x^1
cavi_plain <- function(e) {
  if (!is.call(e) || !is.name(e[[1]])) return(e)
  f <- as.character(e[[1]])
  if (f == "(") return(cavi_plain(e[[2]]))
  if (f == "*" && identical(e[[2]], 1)) return(cavi_plain(e[[3]]))
  if (f %in% c("*", "/", "^") && length(e) == 3 && identical(e[[3]], 1)) return(cavi_plain(e[[2]]))
  e
}

# 類別列：機率是 dirichlet() 的一個向量，讀反應的那一格
cavi_class_rows <- function(E, D, par) {
  cm <- E$cm
  if (length(par) != 1 || !identical(E$blocks[[par]]$form, "dirichlet")) {
    bad <- Filter(\(v) !identical(E$blocks[[v]]$form, "dirichlet"), par)
    cavi_stop(sprintf("has no closed form for `%s`: the probabilities of `%s` read it, and they must be one dirichlet() vector. ",
      c(bad, par)[1], D$target), cavi_other)
  }
  child <- list(decl = D$k, var = par)
  f <- \(values) {
    ids <- simplex_ids(cm, child, values)
    list(elem = ids[cbind(seq_len(nrow(ids)), decl_target(cm, D$k, values))])
  }
  D$type <- "dirichlet"
  D$prob <- par
  cavi_static(E, D, f, "response", all.vars(cm$ir$decls[[D$k]]$rhs))
}

# 和節點無關的馬上算好，其他的留給 cavi_bind()
cavi_static <- function(E, D, f, name, vars) {
  if (any(c(vars, D$target) %in% E$nodes)) D$dyn[[name]] <- f else {
    x <- f(E$cm$values)
    D[names(x)] <- x
  }
  D
}

# 常態列的變異數 c * prod(v^p)：v 是變異數（p = 1）、標準差（2）或精確度（-1）。scales 是每個 v 的元素
cavi_scale <- function(E, D, expr) {
  cm <- E$cm
  k <- D$k
  vars <- intersect(all.vars(expr), E$params)
  moving <- any(all.vars(expr) %in% E$nodes)
  one <- cm$values
  for (v in vars) one[[v]][] <- 1
  for (v in vars) {
    no <- function(why) cavi_stop(sprintf("has no closed form for `%s`: %s. ", v, why), cavi_other)
    form <- E$blocks[[v]]$form
    if (form == "normal") {
      cavi_stop(sprintf("has no closed form for `%s`: the spread of `%s` reads it, and its prior is normal. ", v, D$target),
        "For a standard deviation write half_t(3, scale), for a variance half_t_var(3, scale) or inv_gamma(). Otherwise use cond_ecm() or cond_gibbs()")
    }
    if (form %in% c("beta", "dirichlet")) no(sprintf("the spread of `%s` reads it, and it is a probability", D$target))
    refs <- cavi_refs(expr, v)
    if (length(refs) != 1) no(sprintf("a row of `%s` reads two of its elements", D$target))
    at <- function(x) {
      one[[v]][] <- x
      eval_decl(cm, k, expr, one)^2
    }
    power <- c(variance = 1, sd = 2, precision = -1)[[form]]
    if (max(abs(at(2) / at(1) / 2^power - 1), abs(at(5) / at(1) / 5^power - 1)) > 1e-10) {
      write <- c(variance = "sqrt(%s)", sd = "%s", precision = "1 / sqrt(%s)")[[form]]
      no(sprintf("its prior is that of a %s, so the standard deviation of `%s` must be `%s` times data",
        c(variance = "variance", sd = "standard deviation", precision = "precision")[[form]], D$target, sprintf(write, v)))
    }
    rows <- cavi_rows_of(E, k, refs)
    D$scales <- c(D$scales, list(list(var = v, elem = if (!is.function(rows)) rows)))
    if (is.function(rows)) D$dyn[[paste0("scale", length(D$scales))]] <- rows
  }
  f <- \(values) {
    for (v in vars) values[[v]][] <- 1
    eval_decl(cm, k, expr, values)^2
  }
  if (moving) D$dyn$var_c <- f else D$var_c <- f(cm$values)
  D
}

# 式子裡對變數的引用：a[item[i]] 或 cc，寫成文字
cavi_refs <- function(e, vars) {
  if (is.name(e)) return(if (as.character(e) %in% vars) as.character(e))
  if (!is.call(e)) return(NULL)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) %in% vars) return(deparse1(e))
  unique(unlist(lapply(as.list(e)[-1], \(a) if (!identical(a, quote(expr = ))) cavi_refs(a, vars))))
}

cavi_ref_var <- function(ref) sub("\\[.*$", "", ref)

# 每一列讀到引用的哪個元素。索引讀到節點變數（p[item, z[person]]）時是函數，給節點上的值才知道
cavi_rows_of <- function(E, k, ref) {
  cm <- E$cm
  v <- cavi_ref_var(ref)
  e <- str2lang(ref)
  f <- function(values) {
    values[[v]][] <- seq_along(values[[v]])
    out <- tryCatch(eval_decl(cm, k, e, values), error = function(e) NULL)
    if (is.null(out)) {
      cavi_stop(sprintf("has no closed form for `%s`: a row of `%s` reads several of its elements. ", v, cm$ir$decls[[k]]$target), cavi_other)
    }
    as.integer(out)
  }
  if (any(setdiff(all.vars(e), v) %in% E$nodes)) f else f(cm$values)
}

# 節點變數的引用：每一列是那一組的第幾個維度（單位在 D$unit）
cavi_node_place <- function(E, D, v, elem) {
  g <- which(vapply(E$groups[D$groups], \(G) v %in% G$vars, logical(1)))
  p <- E$groups[[D$groups[g]]]$setup$parts[[v]]
  dim <- integer(length(p$unit_elems))
  dim[as.vector(p$unit_elems)] <- rep(p$cols, each = nrow(p$unit_elems))
  dim <- dim[elem]
  list(group = g, dim = if (length(unique(dim)) == 1) dim[1] else dim)
}

# 展開成乘積之和：list(list(coef = 不含參數的式子, refs = 引用的文字))
cavi_terms <- function(e, E, k) {
  target <- E$cm$ir$decls[[k]]$target
  no <- function(e) {
    # 只含節點變數的式子在每個節點上是已知數
    if (!any(all.vars(e) %in% E$params)) return(list(list(coef = e, refs = character())))
    cavi_stop(sprintf("needs predictors that are sums of products of parameters. `%s` in the predictor of `%s` is not. ", deparse1(e), target),
      if (any(c("%*%", "inprod") %in% all.names(e))) "Write one variable per column, like b1 * x1 + b2 * x2, or use cond_ecm() or cond_gibbs()" else cavi_other)
  }
  times <- function(x, y) if (identical(x, 1)) y else if (identical(y, 1)) x else call("*", x, y)
  product <- function(p, q, e) {
    unlist(lapply(p, \(x) lapply(q, \(y) {
      # 節點變數的平方放進係數，參數的平方沒有封閉形式
      both <- intersect(x$refs, y$refs)
      if (any(vapply(both, cavi_ref_var, "") %in% E$params)) no(e)
      list(coef = Reduce(times, lapply(both, str2lang), times(x$coef, y$coef)), refs = union(x$refs, y$refs))
    })), recursive = FALSE)
  }
  minus <- list(list(coef = -1, refs = character()))
  # 係數只在 cond 成立的列有，其他列是 0（寫成 cond * x 的話，不用的那一邊是 NaN 時也會變成 NaN）
  only <- function(terms, cond, yes) lapply(terms, \(x) list(coef = if (yes) call("ifelse", cond, x$coef, 0) else call("ifelse", cond, 0, x$coef), refs = x$refs))
  walk <- function(e) {
    if (!any(all.vars(e) %in% E$unknown)) return(list(list(coef = e, refs = character())))
    if (is.name(e)) return(list(list(coef = 1, refs = as.character(e))))
    f <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    if (f == "[") {
      inside <- unlist(lapply(as.list(e)[-(1:2)], all.vars))
      if (!is.name(e[[2]]) || any(inside %in% E$params)) return(no(e))
      if (any(inside %in% E$nodes) && !as.character(e[[2]]) %in% E$params) return(no(e))
      return(list(list(coef = 1, refs = deparse1(e))))
    }
    if (f == "(") return(walk(e[[2]]))
    if (f %in% c("+", "-") && length(e) == 2) return(if (f == "+") walk(e[[2]]) else product(minus, walk(e[[2]]), e))
    if (f == "+") return(c(walk(e[[2]]), walk(e[[3]])))
    if (f == "-") return(c(walk(e[[2]]), product(minus, walk(e[[3]]), e)))
    if (f == "*") return(product(walk(e[[2]]), walk(e[[3]]), e))
    if (f == "/" && !any(all.vars(e[[3]]) %in% E$params)) {
      return(product(walk(e[[2]]), list(list(coef = call("/", 1, call("(", e[[3]])), refs = character())), e))
    }
    if (f == "ifelse" && length(e) == 4 && !any(all.vars(e[[2]]) %in% E$params)) {
      # ifelse(c, b[i], b[j]) 每一列只讀一個元素：b[ifelse(c, i, j)]
      x <- lapply(as.list(e)[3:4], cavi_plain)
      one <- vapply(x, \(a) is.call(a) && length(a) == 3 && identical(a[[1]], as.name("[")) && is.name(a[[2]]) && as.character(a[[2]]) %in% E$params, logical(1))
      if (all(one) && identical(x[[1]][[2]], x[[2]][[2]])) return(walk(call("[", x[[1]][[2]], call("ifelse", e[[2]], x[[1]][[3]], x[[2]][[3]]))))
      return(c(only(walk(e[[3]]), e[[2]], TRUE), only(walk(e[[4]]), e[[2]], FALSE)))
    }
    cavi_straight(e, E, k) %||% no(e)
  }
  out <- walk(e)
  # 同樣的乘積合成一項
  key <- vapply(out, \(x) paste(sort(x$refs), collapse = "\r"), character(1))
  lapply(unique(key), \(s) {
    same <- out[key == s]
    list(coef = Reduce(\(a, b) call("+", a, b), lapply(same, `[[`, "coef")), refs = sort(same[[1]]$refs))
  })
}

# 只讀一個元素、而且是它的一次式（使用者的函數、x^1）：係數是 f(1) - f(0)，常數是 f(0)。不是一次式時是 NULL
cavi_straight <- function(e, E, k) {
  ref <- cavi_refs(e, E$params)
  if (length(ref) != 1 || any(all.vars(e) %in% E$nodes) || length(bend_heads(e, cavi_ref_var(ref))) > 0) return(NULL)
  put <- function(e, x) {
    if (identical(deparse1(e), ref)) return(x)
    if (is.call(e)) for (i in seq_along(e)[-1]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- put(e[[i]], x)
    e
  }
  at <- function(x) tryCatch(suppressWarnings(as.numeric(eval_decl(E$cm, k, put(e, x), E$cm$values))), error = function(e) NaN)
  a <- at(0)
  b <- at(1) - a
  straight <- vapply(c(-250, -3.7, 0.4, 19, 1200), \(x) isTRUE(all(abs(at(x) - a - b * x) <= 1e-9 * (abs(a) + abs(b * x) + 1e-300))), logical(1))
  if (!all(straight)) return(NULL)
  list(list(coef = call("-", put(e, 1), put(e, 0)), refs = ref), list(coef = put(e, 0), refs = character()))
}

# ---- 節點上的值 ----------------------------------------------------------------------

# 每一欄是哪一組的第幾個節點（好幾組時是乘積）
cavi_columns <- function(D, X) {
  size <- vapply(X[D$groups], \(x) dim(x)[2], integer(1))
  if (length(size) == 1) return(list(seq_len(size)))
  unname(as.list(expand.grid(lapply(size, seq_len))))
}

# 把跟著節點變的式子換成節點上的值（列 × 欄）。只有一欄時是向量
cavi_bind <- function(E, D, X) {
  if (length(D$groups) == 0) return(D)
  at <- cavi_columns(D, X)
  C <- length(at[[1]])
  D$at <- at
  D$n_col <- C
  if (length(D$dyn) == 0) return(D)
  cols <- lapply(seq_len(C), \(c) {
    values <- E$cm$values
    for (h in seq_along(D$groups)) {
      g <- D$groups[h]
      values <- set_joint(E$groups[[g]]$setup, values, matrix(X[[g]][, at[[h]][c], ], E$groups[[g]]$n))
    }
    lapply(D$dyn, \(f) f(values))
  })
  put <- \(x) {
    x <- lapply(x, rep_len, D$n)
    if (C == 1) x[[1]] else matrix(unlist(x), D$n, C)
  }
  for (name in names(D$dyn)) {
    x <- lapply(cols, `[[`, name)
    j <- as.integer(sub("^[a-z_]*", "", name))
    if (startsWith(name, "coef")) D$coef[[j]] <- put(x) else if (startsWith(name, "elem")) D$elem[[j]] <- put(x) else
      if (startsWith(name, "scale")) D$scales[[j]]$elem <- put(x) else if (name == "response") {
        for (s in names(x[[1]])) D[[s]] <- put(lapply(x, `[[`, s))
      } else D[[name]] <- put(x)
  }
  D
}

# 每一列、每一欄的權重：各組權重的乘積，skip 的那幾組不乘
cavi_weights <- function(D, W, skip = integer()) {
  out <- NULL
  for (h in setdiff(seq_along(D$groups), skip)) {
    w <- W[[D$groups[h]]]
    w <- if (length(D$groups) == 1) w[D$unit[[1]], , drop = FALSE] else w[D$unit[[h]], D$at[[h]], drop = FALSE]
    out <- if (is.null(out)) w else out * w
  }
  out %||% 1
}

# ---- 動差 --------------------------------------------------------------------------

# 依元素取值，形狀照元素的
cavi_pick <- function(x, e) {
  out <- x[e]
  if (is.matrix(e)) dim(out) <- dim(e)
  out
}

# 宣告的每個引用的平均與二階動差，照列（與欄）排。X 是每組節點變數的值（單位 × 節點 × 維度）
cavi_moments <- function(Q, D, X) {
  lapply(seq_along(D$vars), \(j) {
    p <- D$place[[j]]
    if (is.null(p)) {
      q <- Q[[D$vars[j]]]
      return(list(m = cavi_pick(q$mean, D$elem[[j]]), m2 = cavi_pick(q$mean2, D$elem[[j]])))
    }
    x <- X[[D$groups[p$group]]]
    unit <- D$unit[[p$group]]
    x <- if (length(p$dim) == 1 && length(D$groups) == 1) matrix(x[unit, , p$dim], D$n) else {
      at <- D$at[[p$group]]
      matrix(x[cbind(rep(unit, length(at)), rep(at, each = D$n), rep_len(p$dim, D$n))], D$n)
    }
    if (is.matrix(x) && ncol(x) == 1) x <- x[, 1]
    list(m = x, m2 = x^2)
  })
}

# E[(s 項) (t 項)]：兩項都有的引用用二階動差
cavi_pair <- function(D, M, s, t, skip = 0L) {
  a <- setdiff(D$terms[[s]], skip)
  b <- setdiff(D$terms[[t]], skip)
  out <- D$coef[[s]] * D$coef[[t]]
  for (j in union(a, b)) out <- out * (if (j %in% a && j %in% b) M[[j]]$m2 else M[[j]]$m)
  out
}

cavi_first <- function(D, M, terms = seq_along(D$terms), skip = 0L) {
  out <- 0
  for (t in terms) {
    x <- D$coef[[t]]
    for (j in setdiff(D$terms[[t]], skip)) x <- x * M[[j]]$m
    out <- out + x
  }
  out
}

# E[f^2]，f 是全部的項的和
cavi_square <- function(D, M) {
  out <- 0
  n <- length(D$terms)
  for (s in seq_len(n)) for (t in s:n) out <- out + (if (s == t) 1 else 2) * cavi_pair(D, M, s, t)
  pmax(out, 0)
}

# 引用 j 的係數 c1 與其餘 r0：f = r0 + c1 x。給 E[c1]、E[c1^2]、E[c1 r0]
cavi_slope <- function(D, M, j) {
  has <- vapply(D$terms, \(x) j %in% x, logical(1))
  on <- which(has)
  off <- which(!has)
  c2 <- cr <- 0
  for (s in on) for (t in on) c2 <- c2 + cavi_pair(D, M, s, t, skip = j)
  for (s in on) for (t in off) cr <- cr + cavi_pair(D, M, s, t, skip = j)
  list(c1 = cavi_first(D, M, on, skip = j), c2 = c2, cr = cr)
}

# 變異數的 E[1 / v] 與 E[log v]，每列一個。skip 的那個尺度不乘
cavi_precision <- function(Q, D, skip = 0L) {
  w <- 1 / D$var_c
  l <- log(D$var_c)
  for (j in setdiff(seq_along(D$scales), skip)) {
    s <- D$scales[[j]]
    w <- w * cavi_pick(Q[[s$var]]$e_inv, s$elem)
    l <- l + cavi_pick(Q[[s$var]]$e_log, s$elem)
  }
  list(w = w, l = l)
}

# E_q[log p] 的下界，每列（每欄）一個。D 要先經過 cavi_bind()
cavi_rows <- function(Q, D, X) {
  if (D$type == "known") return(D$ll)
  if (D$type == "beta") {
    q <- Q[[D$prob]]
    return(D$offset + D$y * cavi_pick(q$e_log1, D$elem) + (D$size - D$y) * cavi_pick(q$e_log2, D$elem))
  }
  if (D$type == "dirichlet") return(cavi_pick(Q[[D$prob]]$e_log, D$elem))
  M <- cavi_moments(Q, D, X)
  s2 <- cavi_square(D, M)
  out <- switch(D$type,
    gauss = {
      p <- cavi_precision(Q, D)
      -0.5 * p$w * s2 - 0.5 * p$l - 0.5 * log(2 * pi)
    },
    logit = {
      c <- sqrt(s2)
      D$kappa * cavi_first(D, M) - D$size * (c / 2 + log1p(exp(-c)))
    },
    probit = {
      m <- cavi_first(D, M)
      stats::pnorm(ifelse(D$y > 0.5, 1, -1) * m, log.p = TRUE) - (s2 - m^2) / 2
    })
  if (is.null(D$offset)) out else out + D$offset
}

# 列 × 欄的形狀：不跟著節點變的列，每一欄都一樣
cavi_full <- function(x, D) if (is.matrix(x)) x else matrix(rep_len(x, D$n), D$n, D$n_col)

# 不可能的類別：權重 0 乘上 log 0 是 0
cavi_times <- function(w, x) {
  out <- w * x
  if (anyNA(out)) out[w == 0] <- 0
  out
}

cavi_by_unit <- function(x, unit, n) if (nrow(x) == n && identical(as.integer(unit), seq_len(n))) x else sum_by_nodes(x, unit, n)

# ---- 節點變數的 q -----------------------------------------------------------------------

# 第 g 組每個單位、每個節點的 E_q[log p]，其他組照目前的權重取期望
cavi_node_target <- function(E, Q, W, g, X = E$X, decls = E$decls[E$groups[[g]]$from]) {
  n <- E$groups[[g]]$n
  out <- matrix(0, n, dim(X[[g]])[2])
  for (D in decls) {
    r <- cavi_full(cavi_rows(Q, D, X), D)
    h <- match(g, D$groups)
    if (length(D$groups) > 1) r <- cavi_times(cavi_weights(D, W, skip = h), r) %*% (outer(D$at[[h]], seq_len(ncol(out)), "==") + 0)
    out <- out + cavi_by_unit(r, D$unit[[h]], n)
  }
  out
}

# 節點放在目前的 q 之下每個單位的眾數與曲率（R/ecm.R 的 adapt_setup_numeric()，目標換成 E_q[log p]）。
# 和離散變數一起積掉時，每一種類別各放一次。概似有折點時是密的固定格點，放在先驗上
cavi_place <- function(E, Q, W) {
  g <- length(E$groups)
  if (g == 0 || length(E$groups[[g]]$cont) == 0) return(E)
  G <- E$groups[[g]]
  now <- E$cm
  now$values <- cavi_put_means(now$values, Q)
  if (G$kinks) {
    s <- fixed_joint_nodes(now, G$setup)
    E$X[[g]] <- s$node_array
    log_nodes <- matrix(rep(s$log_prior_nodes, each = G$n), G$n)
  } else {
    shape <- E$shape[G$from]
    full <- E$X
    parts <- lapply(seq_len(nrow(G$states)), \(c) {
      whole <- function(Z) {
        X <- array(0, c(G$n, dim(Z)[2], G$dims))
        X[, , G$cont] <- Z
        for (j in seq_along(G$disc)) X[, , G$disc[j]] <- G$states[c, j]
        X
      }
      target <- function(Z) {
        full[[g]] <- whole(array(Z, c(G$n, 1, length(G$cont))))
        cavi_node_target(E, Q, W, g, full, lapply(shape, \(D) cavi_bind(E, D, full)))[, 1]
      }
      if (G$wide) {
        s <- cavi_wide_nodes(E, G, now$values, \(Z) {
          full[[g]] <- whole(Z)
          cavi_node_target(E, Q, W, g, full, lapply(shape, \(D) cavi_bind(E, D, full)))
        }, E$near[[c]])
        return(list(X = whole(s$X), log_nodes = s$log_nodes, near = s$range))
      }
      s <- adapt_setup_numeric(E$cm, G$inner, if (is.null(E$near)) now$values else set_joint(G$inner, now$values, E$near[[c]]), target = target)
      middle <- s$node_array[, which.min(rowSums(s$grid_z^2)), ]
      list(X = whole(s$node_array), log_nodes = s$log_prior_nodes, near = matrix(middle, G$n))
    })
    E$near <- lapply(parts, `[[`, "near")
    E$X[[g]] <- if (length(parts) == 1) parts[[1]]$X else {
      size <- vapply(parts, \(p) dim(p$X)[2], integer(1))
      out <- array(0, c(G$n, sum(size), G$dims))
      for (c in seq_along(parts)) out[, sum(size[seq_len(c - 1)]) + seq_len(size[c]), ] <- parts[[c]]$X
      out
    }
    log_nodes <- do.call(cbind, lapply(parts, `[[`, "log_nodes"))
  }
  E$log_nodes[[g]] <- cavi_known_class(E$cm, G, log_nodes, E$X[[g]])
  for (i in G$from) E$decls[[i]] <- cavi_bind(E, E$shape[[i]], E$X)
  E
}

# 可能有兩個高點的分配：節點等距，蓋住每個單位有機率的範圍（比最高點低 36 以內），間隔不超過最窄的高點的標準差的 0.7 倍。
# 等距的和對平滑而且兩端是 0 的函數很準（誤差約是 exp(-2 (pi sd / 間隔)^2)）。兩個變數是乘積格點；三個以上沒有這樣做。
# target(Z)：Z 是單位 × 節點 × 維度，給單位 × 節點。使用者給的節點數不夠時用需要的數。from 是上一次的範圍
cavi_wide_nodes <- function(E, G, values, target, from = NULL) {
  D <- length(G$cont)
  n <- G$n
  now <- E$cm
  now$values <- values
  sd <- latent_prior_sd(now, G$inner, values)
  middle <- get_joint(G$inner, values)
  for (p in G$inner$parts) if (p$block$update != "mvnormal") {
    middle[, p$cols] <- replace(numeric(length(p$unit_elems)), E$cm$elem_of_row[[p$block$prior_decl]], decl_args(now, p$block$prior_decl, values)$mean)[as.vector(p$unit_elems)]
  } else middle[, p$cols] <- mvn_prior(now, p$block$prior_decl, values)$mean
  lo <- from$lo %||% (middle - rep(8 * sd, each = n))
  hi <- from$hi %||% (middle + rep(8 * sd, each = n))
  build <- function(K) {
    grid <- as.matrix(expand.grid(lapply(K, \(k) seq(0, 1, length.out = k))))
    X <- array(0, c(n, nrow(grid), D))
    for (j in seq_len(D)) X[, , j] <- lo[, j] + outer(hi[, j] - lo[, j], grid[, j])
    list(X = X, grid = grid)
  }
  most <- c(601, 101)[D]
  K <- rep(c(81, 41)[D], D)
  for (pass in 1:8) {
    B <- build(K)
    TT <- target(B$X)
    TT[!is.finite(TT)] <- -Inf
    on <- TT > apply(TT, 1, max) - 36
    before <- hi - lo
    narrow <- 0 * sd + Inf
    for (j in seq_len(D)) {
      at <- round(B$grid[, j] * (K[j] - 1)) + 1
      # 這個維度上每個位置：另一個維度取最高的
      top <- vapply(seq_len(K[j]), \(i) do.call(pmax, lapply(which(at == i), \(q) TT[, q])), numeric(n))
      top <- matrix(top, n)
      keep <- matrix(vapply(seq_len(K[j]), \(i) rowSums(on[, at == i, drop = FALSE]) > 0, logical(n)), n)
      first <- max.col(keep, ties.method = "first")
      last <- max.col(keep, ties.method = "last")
      h <- before[, j] / (K[j] - 1)
      # 到了邊上就放寬
      new_lo <- lo[, j] + ifelse(first == 1, -before[, j] / 2, (first - 2) * h)
      new_hi <- lo[, j] + ifelse(last == K[j], 1.5 * before[, j], last * h)
      # 高點的標準差：格點上的二階差分
      if (K[j] > 2) {
        i <- 2:(K[j] - 1)
        curve <- 2 * top[, i, drop = FALSE] - top[, i - 1, drop = FALSE] - top[, i + 1, drop = FALSE]
        peak <- curve > 0 & top[, i, drop = FALSE] >= pmax(top[, i - 1, drop = FALSE], top[, i + 1, drop = FALSE]) & top[, i, drop = FALSE] > apply(top, 1, max) - 20
        s <- h / sqrt(do.call(pmax, c(as.data.frame(ifelse(peak & is.finite(curve), curve, 1e-12)), 1e-12)))
        narrow[j] <- min(s / (new_hi - new_lo))
      }
      lo[, j] <- new_lo
      hi[, j] <- new_hi
    }
    if (all(hi - lo > 0.7 * before & hi - lo <= 1.01 * before)) break
  }
  user <- as.list(stats::setNames(G$inner$n_nodes_user, names(G$inner$n_nodes)))
  need <- pmin(pmax(ceiling(1 / (0.7 * narrow)) + 1, c(41, 31)[D]), most)
  given <- unlist(lapply(G$inner$parts, \(p) rep(if (isTRUE(user[[p$var]])) G$inner$n_nodes[[p$var]] else NA, length(p$cols))))
  K <- pmax(need, given, na.rm = TRUE)
  B <- build(K)
  h <- rowSums(log((hi - lo) / rep(K - 1, each = n)))
  list(X = B$X, log_nodes = matrix(h, n, dim(B$X)[2]), range = list(lo = lo, hi = hi))
}

# q 的下界與節點的權重。最後一組（一起積掉的變數）積掉之後不必另外算熵。好幾組時最後一組先算一次：
# 它的節點可能剛放好，權重還是舊的
cavi_state <- function(E, Q, W) {
  last <- length(E$groups)
  value <- E$constant
  for (g in if (last > 1) c(last, seq_len(last)) else seq_len(last)) {
    LL <- E$log_nodes[[g]] + cavi_node_target(E, Q, W, g)
    ll <- row_logsumexp(LL)
    W[[g]] <- exp(LL - ll)
  }
  if (last > 0) value <- value + sum(ll)
  for (g in seq_len(max(last - 1, 0))) {
    w <- W[[g]]
    on <- w > 0
    value <- value + sum(w[on] * (E$log_nodes[[g]][on] - log(w[on])))
  }
  for (D in E$decls) if (last == 0 || !last %in% D$groups) {
    r <- cavi_rows(Q, D, E$X)
    value <- value + (if (length(D$groups) > 0) sum(cavi_times(cavi_weights(D, W), cavi_full(r, D))) else sum(rep_len(r, D$n)))
  }
  for (v in names(Q)) value <- value + cavi_block_bound(E, Q[[v]], v)
  list(value = value, W = W)
}

# 一個區塊在下界裡的部分：熵，加上不在宣告裡的先驗（常態的先驗是宣告，只差截斷的機率）
cavi_block_bound <- function(E, q, v) {
  b <- E$blocks[[v]]
  if (b$form == "normal") {
    out <- sum(q$entropy[b$free])
    if (any(is.finite(c(b$lower, b$upper)))) {
      k <- E$plan[[v]]$prior_decl
      out <- out - sum(log_trunc_mass(dist_entry("dnorm"), decl_bounds(E$cm, k, E$cm$values), decl_args(E$cm, k, E$cm$values)))
    }
    return(out)
  }
  if (b$form == "beta") {
    return(sum((lbeta(q$shape1, q$shape2) - lbeta(b$shape10, b$shape20) + (b$shape10 - q$shape1) * q$e_log1 + (b$shape20 - q$shape2) * q$e_log2)[b$free]))
  }
  if (b$form == "dirichlet") {
    e <- which(b$free)
    total <- \(x) sum(lgamma(rowsum(x[e], b$row[e])))
    return(sum((lgamma(q$alpha) - lgamma(b$alpha0) + (b$alpha0 - q$alpha) * q$e_log)[e]) - total(q$alpha) + total(b$alpha0))
  }
  prior <- if (b$prior == "inv_gamma") {
    b$shape0 * log(b$scale0) - lgamma(b$shape0) - (b$shape0 + 1) * q$e_log - b$scale0 * q$e_inv
  } else {
    # v ~ IG(df / 2, df / u)、u ~ IG(1 / 2, 1 / A^2)
    u_log <- log(q$aux_scale) - digamma(q$aux_shape)
    u_inv <- q$aux_shape / q$aux_scale
    (b$df / 2) * (log(b$df) - u_log) - lgamma(b$df / 2) - (b$df / 2 + 1) * q$e_log - b$df * u_inv * q$e_inv -
      log(b$scale0) - lgamma(0.5) - 1.5 * u_log - u_inv / b$scale0^2 + cavi_ig_entropy(q$aux_shape, q$aux_scale)
  }
  # 先驗與熵都用變異數的尺度寫，換變數的 Jacobian 在兩者之間抵消
  sum((prior + cavi_ig_entropy(q$shape, q$scale))[b$free])
}

cavi_ig_entropy <- function(a, b) a + log(b) + lgamma(a) - (1 + a) * digamma(a)

# ---- 參數區塊的更新 --------------------------------------------------------------------

cavi_update <- function(E, Q, W, v) {
  b <- E$blocks[[v]]
  n <- length(b$free)
  one <- two <- count <- numeric(n)
  add <- function(D, x, elem, w) {
    # 讀到節點變數的列：對節點取期望
    if (length(D$groups) > 0) {
      if (is.matrix(elem)) return(sum_by(as.numeric(cavi_full(w * x, D)), as.integer(elem), n))
      x <- rowSums(w * x)
    }
    sum_by(rep_len(as.numeric(x), D$n), elem, n)
  }
  for (i in b$from) {
    D <- E$decls[[i]]
    w <- if (length(D$groups) > 0) cavi_weights(D, W) else 1
    if (b$form == "beta") {
      one <- one + add(D, D$y, D$elem, w)
      two <- two + add(D, D$size - D$y, D$elem, w)
      next
    }
    if (b$form == "dirichlet") {
      one <- one + add(D, 1, D$elem, w)
      next
    }
    M <- cavi_moments(Q, D, E$X)
    if (b$form != "normal") {
      j <- which(vapply(D$scales, `[[`, "", "var") == v)
      e <- D$scales[[j]]$elem
      two <- two + add(D, cavi_square(D, M) * cavi_precision(Q, D, skip = j)$w, e, w) / 2
      count <- count + (if (is.matrix(e)) add(D, 1, e, w) else tabulate(e, n)) / 2
      next
    }
    j <- match(v, D$vars)
    s <- cavi_slope(D, M, j)
    if (D$type == "gauss") {
      p <- cavi_precision(Q, D)$w
      one <- one + add(D, p * s$c2, D$elem[[j]], w)
      two <- two + add(D, -p * s$cr, D$elem[[j]], w)
    } else if (D$type == "logit") {
      p <- pg_mean(D$size, sqrt(cavi_square(D, M)))
      one <- one + add(D, p * s$c2, D$elem[[j]], w)
      two <- two + add(D, D$kappa * s$c1 - p * s$cr, D$elem[[j]], w)
    } else {
      one <- one + add(D, s$c2, D$elem[[j]], w)
      m <- cavi_first(D, M)
      # probit_latent_mean() 的結果照 y 的形狀
      y <- if (is.matrix(m) && !is.matrix(D$y)) matrix(D$y, nrow(m), ncol(m)) else D$y
      two <- two + add(D, probit_latent_mean(y, m) * s$c1 - s$cr, D$elem[[j]], w)
    }
  }
  switch(b$form,
    normal = cavi_q_normal(two / one, 1 / sqrt(one), b, Q[[v]]),
    beta = cavi_q_beta(b, b$shape10 + one, b$shape20 + two),
    dirichlet = cavi_q_dirichlet(b, b$alpha0 + one),
    if (b$prior == "inv_gamma") cavi_q_scale(b, b$shape0 + count, b$scale0 + two) else {
      aux_shape <- (b$df + 1) / 2
      aux_scale <- b$df * Q[[v]]$e_inv + 1 / b$scale0^2
      cavi_q_scale(b, b$df / 2 + count, b$df * aux_shape / aux_scale + two, aux_shape + 0 * two, aux_scale)
    })
}

# ---- 每個區塊的 q ---------------------------------------------------------------------

# 一個點，標準差是 0
cavi_q_point <- function(x, b) {
  list(form = "normal", mean = x, sd = 0 * x, mu = x, sigma = 0 * x, lower = b$lower, upper = b$upper, entropy = 0 * x, mean2 = x^2)
}

# 常態的 q，在 [lower, upper] 截斷。固定的元素照舊
cavi_q_normal <- function(mu, sigma, b, old = NULL) {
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
    # 界在很遠的尾端（30 個標準差以上）：上面的式子是大數相減。離界的距離幾乎是指數分配，用級數
    side <- ifelse(lo > 30, 1, -1)
    a <- ifelse(lo > 30, lo, -hi)
    far <- which(cut & a > 30 & (hi - lo) * a > 45)
    if (length(far) > 0) {
      a <- a[far]
      m <- 1 / a - 2 / a^3 + 10 / a^5 - 74 / a^7
      out$mean[far] <- ifelse(side > 0, b$lower, b$upper)[far] + side[far] * sigma[far] * m
      out$sd[far] <- sigma[far] * sqrt(1 / a^2 - 6 / a^4 + 50 / a^6 - 518 / a^8)
      out$entropy[far] <- 0.5 + log(sigma[far]) - log(a + m) + a * m / 2
    }
  }
  if (!all(b$free)) {
    x <- if (is.null(old)) mu else old$mean
    out$mean[!b$free] <- out$mu[!b$free] <- x[!b$free]
    out$sd[!b$free] <- out$sigma[!b$free] <- 0
  }
  out$mean2 <- out$mean^2 + out$sd^2
  out
}

# 變異數 v ~ IG(shape, scale) 的 q。mean 與 sd 是參數本身的（變異數、標準差或精確度）
cavi_q_scale <- function(b, shape, scale, aux_shape = NULL, aux_scale = NULL) {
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

# 機率。固定在 0 的元素，對數用 -700 代替負無限大，乘上 0 才是 0
cavi_q_beta <- function(b, shape1, shape2) {
  s <- shape1 + shape2
  out <- list(form = "beta", mean = shape1 / s, sd = sqrt(shape1 * shape2 / (s^2 * (s + 1))), shape1 = shape1, shape2 = shape2,
    e_log1 = digamma(shape1) - digamma(s), e_log2 = digamma(shape2) - digamma(s))
  if (!all(b$free)) {
    x <- b$at[!b$free]
    out$mean[!b$free] <- x
    out$sd[!b$free] <- 0
    out$e_log1[!b$free] <- pmax(log(x), -700)
    out$e_log2[!b$free] <- pmax(log1p(-x), -700)
  }
  out
}

cavi_q_dirichlet <- function(b, alpha) {
  s <- as.numeric(rowsum(alpha, b$row))[b$row]
  out <- list(form = "dirichlet", mean = alpha / s, sd = sqrt(alpha * (s - alpha) / (s^2 * (s + 1))), alpha = alpha, total = s,
    e_log = digamma(alpha) - digamma(s))
  if (!all(b$free)) {
    x <- b$at[!b$free]
    out$mean[!b$free] <- x
    out$sd[!b$free] <- 0
    out$e_log[!b$free] <- pmax(log(x), -700)
  }
  out
}
