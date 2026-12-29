# 規劃器：決定每個區塊怎麼更新 --------------------------------------------------

#' Plan the block updates of a model
#'
#' Each estimated variable is one block. A block is updated by an exact normal
#' draw (`"normal"`) when its prior is normal (possibly truncated) and every
#' declaration that reads it has a logit, probit or normal likelihood in which
#' the block enters the linear predictor as an affine function and does not
#' enter the scale.
#'
#' A block is updated by an exact gamma draw (`"gamma"`) when its prior is
#' an untruncated gamma and every declaration that reads it is a normal (or
#' lognormal) likelihood whose mean does not depend on the block and whose
#' precision `1 / sd^2` is `c * x` with `c` free of the block, as in
#' `y ~ normal(mu, 1 / sqrt(tau))` (a precision with a gamma prior). In the
#' same way a block with an untruncated inverse gamma prior whose children
#' have variance `sd^2 = c * x`, as in `y ~ normal(mu, sqrt(s2))`, gets an exact
#' inverse gamma draw (`"invgamma"`).
#'
#' An asymmetric Laplace likelihood (`asymmetric_laplace()`, quantile
#' regression) also gives exact normal draws in [cond_gibbs()], through its
#' normal mixture (Kozumi & Kobayashi, 2011). [cond_ecm()] treats those blocks
#' as numerical ones.
#'
#' Otherwise the block gets random-walk Metropolis–Hastings
#' (`"mh"`), one independent proposal per element.
#'
#' The affine check reads the expression itself: sums, differences, and products
#' or quotients in which one factor reads the block. A block inside `max()`,
#' `abs()`, `ifelse()` or a function of your own does not pass and gets a
#' numerical update. For indexes that depend on a class the predictor is also
#' evaluated at random values and compared with `c0 + c1 * x`.
#'
#' A vector with a normal prior that the rows read as a sum, such as the
#' weights of a smooth curve `Z %*% w`, is drawn together with its SD
#' (`"curve"`) when that SD is an unknown that only this prior reads:
#' first the SD with the vector integrated out, then the vector as one normal
#' draw. This holds for logit, probit and normal rows and up to 200
#' elements (1000 when the vector is marked `laplace()`). A vector with another
#' SD is a `"coef"` block (see below).
#'
#' In all other cases every row of a child declaration has to read at most one
#' element of a block, with no deterministic declaration in between, for an
#' exact draw.
#'
#' @section Exact draws given auxiliary variables:
#' Some blocks have no closed form, but have one given auxiliary variables.
#' [cond_gibbs()] draws them exactly with `mh = "newton"` (the default) and
#' uses the random walk with `mh = "rw"`. [cond_ecm()] treats them as `"mh"`
#' blocks. `print()` shows them as follows.
#'
#' * `"normal"`: the prior of the block is `asymmetric_laplace()` (a quantile
#'   regression of a latent variable). Given the exponential mixing variables
#'   the prior is normal.
#' * `"coef"`: a normal prior, and a row reads several elements, as in
#'   `X %*% beta`. The elements of a unit are drawn together.
#' * `"scale"`: the scale of an `asymmetric_laplace()` with a `half_t_var()` or
#'   `inv_gamma()` prior, or a standard deviation or variance with a `half_t()`
#'   or `half_t_var()` prior. The draw is inverse gamma.
#'
#' @section Steps for several blocks:
#' * An item step proposes two normal blocks of the same items together, such
#'   as `a` and `b` in `a[item] * (theta[person] - b[item])` or
#'   `a[item] * theta[person] - b[item]`, with a logit or probit link. It is a
#'   Metropolis-Hastings step with a Fisher scoring proposal and without the
#'   augmentation variables. It runs before the usual draws of `a` and `b`,
#'   which stay. Items that nearly everybody solves mix slowly without it.
#'   `cond_plan()` adds this step by itself when exactly two blocks fit
#'   (for `mh = "newton"`).
#' * `joint = list(c("beta", "gamma"))` draws normal blocks as one vector
#'   from their joint normal conditional. The blocks must add up in the linear
#'   predictor. If they are the two parameters of an item, the item step is
#'   added.
#'   Coefficients that are strongly correlated because a covariate is far
#'   from 0 (an intercept and the slope of a year) are drawn as one vector
#'   without a request.
#' * `marginalize = list(theta = "zeta")` draws `theta` with `zeta` summed out,
#'   and then `zeta` given `theta`, in one step. For several blocks use both:
#'   `joint = list(c("lam", "rho")), marginalize = list(lam = "zeta")`.
#' * `cut = list(theta = "lt")` leaves the declaration of `lt` out of the
#'   conditional distribution of `theta`: the response times then do not
#'   change the abilities. The draws no longer come from one joint posterior,
#'   and [cond_ecm()] refuses such a plan. Group moves that change `theta` are
#'   left out, and `theta` is drawn before the blocks that depend on it.
#'   With a cut, the distribution of the draws also depends on how fast the
#'   other blocks follow `theta` (Plummer, 2015). So the normal blocks in the
#'   declaration of `lt` are drawn together, with the largest one summed out,
#'   unless `joint` or `marginalize` names one of them. A warning says when
#'   this is not possible.
#'
#' @param cm A `jaba_cond` object from [cond_model()].
#' @param joint A list of character vectors: the blocks to draw together. Item
#'   steps for the other blocks are found automatically; `FALSE` turns them off
#'   (and the joint step of a `cut`).
#' @param marginalize A named list: `list(theta = "zeta")` sums `zeta` out of
#'   the draw of `theta`.
#' @param cut A named list: `list(theta = "lt")` leaves the declaration of `lt`
#'   out of the conditional of `theta`.
#' @return An object of class `jaba_cond_plan`: one entry per block.
#' @references Plummer, M. (2015). Cuts in Bayesian graphical models. *Statistics
#'   and Computing, 25*(1), 37-43.
#' @export
cond_plan <- function(cm, joint = NULL, marginalize = NULL, cut = NULL) keep_seed(cond_plan_impl(cm, joint, marginalize, cut))

# 規劃器的數值檢查用到亂數（擾動值），keep_seed() 讓使用者的 .Random.seed 不受影響
cond_plan_impl <- function(cm, joint = NULL, marginalize = NULL, cut = NULL) {
  cut <- check_cut(cm, cut)
  blocks <- lapply(cm$est_vars, \(v) plan_block_cut(cm, v, cut[[v]]))
  names(blocks) <- cm$est_vars
  for (v in names(cm$fixed)) {
    b <- blocks[[v]]
    if (b$update %in% c("invwishart", "wishart", "curve")) {
      stop(sprintf("jaba: fix() on single elements of `%s` is not available; it is a %s block", v, b$update), call. = FALSE)
    }
    blocks[[v]]$free <- free_mask(cm, v, b$n_elem)
    if (b$update == "dirichlet") blocks[[v]]$hold <- as.vector(cm$fixed[[v]])
  }
  for (v in intersect(names(cm$labels), cm$est_vars)) blocks[[v]]$labels <- elem_names(v, length(cm$values[[v]]), cm)
  for (v in names(cm$ordered)) {
    if (blocks[[v]]$update != "mh") {
      stop(sprintf("jaba: ordered() on `%s` needs an MH block; it is a %s block", v, blocks[[v]]$update),
        call. = FALSE)
    }
  }
  if (!is.null(cm$cml)) {
    if (length(joint) > 0 && !isFALSE(joint) || length(marginalize) > 0 || length(cut) > 0) {
      stop("jaba: `joint`, `marginalize` and `cut` are not available with conditional likelihood (cml)", call. = FALSE)
    }
    blocks <- plan_cml(cm, blocks)
  }
  # 使用者要和別的區塊一起抽的向量，以及有 cut 時，不和標準差一起抽
  for (v in names(blocks)) {
    if (identical(blocks[[v]]$update, "curve") && (length(cut) > 0 || v %in% c(names(marginalize), unlist(marginalize), if (!isFALSE(joint)) unlist(joint)))) {
      blocks[[v]]$update <- "mh"
    }
    more <- if (is.null(cm$cml)) exact_update(cm, v, blocks[[v]])
    blocks[[v]][names(more)] <- more
  }
  out <- structure(blocks, class = "jaba_cond_plan")
  groups <- if (is.null(cm$cml)) plan_groups_all(cm, blocks, joint, marginalize)
  if (length(cut) > 0 && !isFALSE(joint)) groups <- c(groups, cut_groups(cm, blocks, groups))
  if (length(groups) > 0) attr(out, "groups") <- groups
  if (length(cut) > 0) attr(out, "cut") <- cut
  out
}

# cut = list(theta = "lt")：名稱要對，而且 theta 真的有被 lt 讀到
check_cut <- function(cm, cut) {
  if (length(cut) == 0) return(NULL)
  if (!is.list(cut) || is.null(names(cut)) || !all(vapply(cut, is.character, logical(1)))) {
    stop("jaba: `cut` must be a named list, like list(theta = \"lt\")", call. = FALSE)
  }
  target <- vapply(cm$ir$decls, `[[`, character(1), "target")
  for (v in names(cut)) {
    if (v %in% names(held_whole(cm))) {
      stop(sprintf("jaba: `cut` names `%s`, which fix() holds completely, so there is nothing to cut", v), call. = FALSE)
    }
    check_block_names(v, cm$est_vars, "cut")
    readers <- unique(target[cm$ir$row_decl[var_reads(cm, v)$row]])
    bad <- setdiff(cut[[v]], readers)
    if (length(bad) > 0) {
      stop(sprintf("jaba: in `cut`, the declaration of `%s` does not read `%s`; these do: %s", bad[1], v, paste(readers, collapse = ", ")),
        call. = FALSE)
    }
  }
  cut
}

check_block_names <- function(names, choices, arg) {
  bad <- setdiff(names, choices)
  if (length(bad) == 0) return(invisible())
  stop(sprintf("jaba: in `%s`, `%s` is not a block of the model.%s The blocks are: %s", arg, bad[1], did_you_mean(bad[1], choices),
    paste(choices, collapse = ", ")), call. = FALSE)
}

# 拿掉 cut 的宣告之後再規劃：讀到 v 的列裡沒有它們
plan_block_cut <- function(cm, v, cut) {
  if (is.null(cut)) return(plan_block(cm, v))
  k <- which(vapply(cm$ir$decls, \(d) d$target %in% cut && d$target != v, logical(1)))
  reads <- cm$ir$reads[[v]]
  cm$ir$reads[[v]] <- reads[!cm$ir$row_decl[reads$row] %in% k, , drop = FALSE]
  b <- plan_block(cm, v)
  b$cut <- k
  b
}

# cut 之後的抽樣不是來自同一個聯合分配，給定 theta 的那些參數要跟得上 theta 每一次的新值，結果才是
# cut 分配（Plummer, 2015）。逐一抽時係數會偏向舊的 theta，所以把 cut 的宣告裡的常態區塊合成一步，
# 元素最多的那個（每人一個）積分掉。做不到時發出警告
cut_groups <- function(cm, blocks, groups) {
  used <- unlist(lapply(Filter(\(g) g$kind == "normal", groups), \(g) c(g$vars, g$out)))
  cut <- unique(unlist(lapply(blocks, `[[`, "cut")))
  out <- list()
  for (k in cut) {
    member <- Filter(\(b) is.null(b$cut) && k %in% c(b$prior_decl, vapply(b$children, `[[`, integer(1), "decl")), blocks)
    # 尺度不必一起抽
    member <- Filter(\(b) (b$exact %||% b$update) %in% c("normal", "coef", "mh", "mvnormal", "lasso"), member)
    if (length(member) < 2 || any(names(member) %in% used)) next
    member <- member[order(vapply(member, `[[`, numeric(1), "n_elem"))]
    vars <- names(member)
    last <- length(vars)
    g <- tryCatch(normal_group(cm, blocks, vars[-last], vars[last]), error = function(e) NULL) %||%
      tryCatch(normal_group(cm, blocks, vars), error = function(e) NULL)
    if (is.null(g)) {
      warning(sprintf(paste0("jaba: with this `cut` the blocks %s are drawn one after another. They follow the variable that is cut only slowly, ",
        "so their draws can be off. Use `joint` and `marginalize` for as many of them as possible"), paste0("`", vars, "`", collapse = ", ")),
        call. = FALSE)
      next
    }
    out <- c(out, list(g))
    used <- c(used, vars)
  }
  out
}

# 合併步驟：使用者要求的，加上自動找到的題目步驟
plan_groups_all <- function(cm, blocks, joint, marginalize) {
  if (is.character(joint)) joint <- list(joint)
  auto <- !isFALSE(joint)
  joint <- if (isFALSE(joint)) list() else joint
  if (!is.null(joint) && (!is.list(joint) || !all(vapply(joint, \(x) is.character(x) && length(unique(x)) > 1, logical(1))))) {
    stop("jaba: `joint` must be a list of blocks to draw together, like list(c(\"a\", \"b\")), or FALSE", call. = FALSE)
  }
  # 整個固定的變數不必抽：留下組裡其他的
  known <- names(held_whole(cm))
  joint <- Filter(\(x) length(x) > 1, lapply(joint, setdiff, y = known))
  check_block_names(unlist(joint), names(blocks), "joint")
  twice <- unlist(joint)[duplicated(unlist(joint))]
  if (length(twice) > 0) stop(sprintf("jaba: in `joint`, `%s` is in two groups", twice[1]), call. = FALSE)
  if (length(marginalize) > 0 && (!is.list(marginalize) || is.null(names(marginalize)) ||
    !all(vapply(marginalize, \(x) is.character(x) && length(x) == 1, logical(1))))) {
    stop("jaba: `marginalize` must be a named list with one block each, like list(theta = \"zeta\")", call. = FALSE)
  }
  marginalize <- marginalize[!(names(marginalize) %in% known | vapply(marginalize, \(x) all(x %in% known), logical(1)))]
  check_block_names(c(names(marginalize), unlist(marginalize)), names(blocks), "marginalize")
  out <- list()
  for (vars in c(joint, as.list(setdiff(names(marginalize), unlist(joint))))) {
    z <- unique(unlist(marginalize[vars], use.names = FALSE))
    if (length(z) > 1) stop(sprintf("jaba: `marginalize` gives two blocks for %s; one can be summed out", paste(vars, collapse = " + ")), call. = FALSE)
    if (any(z %in% vars)) stop(sprintf("jaba: `%s` cannot be drawn and summed out in the same step", z), call. = FALSE)
    item <- if (length(vars) == 2 && is.null(z)) item_group(cm, blocks[[vars[1]]], blocks[[vars[2]]])
    out <- c(out, list(item %||% normal_group(cm, blocks, vars, z)))
  }
  # 使用者已經放進某一組的區塊不再自動配對
  if (!auto) return(out)
  left <- \(groups) blocks[setdiff(names(blocks), unlist(lapply(groups, \(g) c(g$vars, g$out))))]
  items <- find_item_groups(cm, left(out))
  c(items, find_line_groups(cm, left(c(items, out))), out)
}

# CML：題目參數合成一個 "cml" 區塊，theta 與它的超參數不更新
plan_cml <- function(cm, blocks) {
  cml <- cm$cml
  vars <- cml$item_vars
  free <- lapply(vars, \(v) free_mask(cm, v, length(cm$values[[v]])))
  names(free) <- vars
  blocks <- blocks[setdiff(names(blocks), c(cml$excluded, vars))]
  blocks$.cml <- list(var = ".cml", update = "cml", vars = vars, support = cml$support, free = free,
    n_elem = sum(lengths(free)), children = list())
  blocks
}

plan_block <- function(cm, v) {
  ir <- cm$ir
  prior_decl <- which(vapply(ir$decls, \(d) d$target == v && d$type == "stoch", logical(1)))
  if (length(prior_decl) != 1) {
    stop(sprintf("jaba: `%s` must be defined by exactly one declaration", v), call. = FALSE)
  }
  prior <- ir$decls[[prior_decl]]
  # 先驗只有自由元素的列，區塊的長度照變數
  n_elem <- length(cm$values[[v]])
  if (prior$dist == "dmnorm") return(plan_mvn_block(cm, v, prior_decl))
  if (prior$dist %in% mat_dists) return(plan_mat_block(cm, v, prior_decl))
  # 向量值與離散的先驗先處理：Dirichlet 的子宣告每列讀整個向量，不走 child_maps() 的檢查
  if (prior$dist == "ddirch") {
    rows <- ddirch_rows(cm, prior_decl)
    # 固定的機率向量沒有先驗列，但資料可以讀
    all_rows <- if (is.null(cm$fixed[[v]])) rows else asplit(matrix(seq_len(n_elem), ncol = row_length(cm$fixed[[v]])), 1)
    return(list(var = v, prior_decl = prior_decl, n_elem = n_elem, rows = rows,
      children = dirichlet_children(cm, v, lapply(all_rows, as.vector)), update = "dirichlet", support = c(0, 1)))
  }
  if ((is_cat_dist(prior$dist) || prior$dist == "dbern") && reads_several_in_row(cm, v, prior_decl)) {
    return(plan_discrete_joint(cm, v, prior_decl))
  }
  # multi_normal() 的平均讀到 v（成長曲線的平均、潛在迴歸的係數）：這些宣告另外處理，常態區塊改成聯合抽樣
  mvn_kids <- mvn_mean_children(cm, v)
  children <- child_maps(cm, v, skip = vapply(mvn_kids, `[[`, integer(1), "decl"))
  if (length(mvn_kids) > 0) {
    ok <- prior$dist == "dnorm" && !prior$truncated &&
      all(vapply(children, `[[`, character(1), "type") %in% c("logit", "probit", "gauss")) &&
      all(vapply(children, \(ch) !isTRUE(ch$dynamic) && is_affine(cm, v, ch), logical(1))) &&
      all(vapply(mvn_kids, \(ch) is_mvn_mean_affine(cm, v, ch), logical(1)))
    if (!ok) {
      stop(sprintf(paste("jaba: `%s` is read by the mean of a multi_normal(); it needs an untruncated normal",
        "prior and every reader affine in it"), v), call. = FALSE)
    }
    return(list(var = v, prior_decl = prior_decl, n_elem = n_elem, children = children,
      mvn_children = mvn_kids, update = "normal", support = c(-Inf, Inf)))
  }
  if (is_cat_dist(prior$dist) || prior$dist == "dbern") {
    levels <- discrete_levels(cm, prior_decl, cm$values)
    coupled <- any(vapply(children, \(ch) isTRUE(ch$multi), logical(1)))
    return(list(var = v, prior_decl = prior_decl, n_elem = n_elem, children = children,
      update = "discrete", levels = levels, support = range(levels), coupled = coupled))
  }
  is_ord <- v %in% names(cm$ordered)
  if (is_ord || any(vapply(children, \(ch) isTRUE(ch$multi), logical(1)))) {
    return(plan_curve(cm, plan_unit_block(cm, v, prior_decl, children)))
  }
  child_types <- vapply(children, `[[`, character(1), "type")
  normal_ok <- !is_ord && prior$dist == "dnorm" &&
    all(child_types %in% c("logit", "probit", "gauss", "ald")) &&
    all(vapply(children, \(ch) is_affine(cm, v, ch), logical(1)))
  scale_ok <- function(dist, power) {
    !is_ord && !normal_ok && prior$dist == dist && !prior$truncated && length(children) > 0 &&
      all(child_types == "gauss") &&
      all(vapply(children, \(ch) is_scale_linear(cm, v, ch, power), logical(1)))
  }
  gamma_ok <- scale_ok("dgamma", -2)
  invgamma_ok <- scale_ok("dinvgamma", 2)
  # Laplace 先驗（double_exponential()，也就是 tau = 0.5 的 dald）加上可以化成常態的子宣告：貝氏 lasso。
  # Gibbs 用常態的尺度混合（每個元素一個 tau2，1 / tau2 是逆高斯），ECM 用軟門檻的精確 CM 步
  lasso_ok <- !is_ord && prior$dist == "dald" && !prior$truncated && is_laplace_prior(cm, prior_decl) &&
    all(child_types %in% c("logit", "probit", "gauss")) &&
    all(vapply(children, \(ch) is_affine(cm, v, ch), logical(1)))
  beta_ok <- !is_ord && prior$dist == "dbeta" && !prior$truncated && length(children) > 0 &&
    all(vapply(children, \(ch) is_prob_identity(cm, v, ch), logical(1)))
  list(
    var = v,
    prior_decl = prior_decl,
    n_elem = n_elem,
    children = children,
    update = if (normal_ok) "normal" else if (lasso_ok) "lasso" else if (gamma_ok) "gamma" else if (invgamma_ok) "invgamma"
      else if (beta_ok) "beta" else "mh",
    support = block_support(cm, prior_decl),
    reach = if (normal_ok || lasso_ok) prior_reach(cm, prior_decl)
  )
}

# 先驗容許這個變數有多大
prior_reach <- function(cm, k) {
  a <- tryCatch(decl_args(cm, k, cm$values), error = function(e) NULL)
  s <- max(1, unlist(a[c("sd", "sigma")]))
  if (is.finite(s)) s else 1
}

# 仿射係數用 eta(t) - eta(0) 求。變數的單位很大（1e16，係數 1e-8）時 t = 1 的差被 eta 的捨入誤差蓋掉，
# 所以 t 跟著變數的大小走。平常的單位是 1；2 的次方，除回去沒有捨入
affine_step <- function(b, values) {
  m <- max(b$reach, abs(values[[b$var]]), 1)
  if (is.finite(m) && m > 1e4) 2^ceiling(log2(m)) else 1
}

# 兩個預測值只差捨入誤差。容許的誤差跟著預測值的大小走：反應的單位很小時，用 1 當下限什麼都算相同
same_eta <- function(eta, pred, c0 = 0) max(abs(eta - pred), 0) <= 1e-8 * max(abs(eta), abs(c0), 0)

# 式子裡出現的所有函數名稱（用來判斷是否含使用者自訂 R 函數而需退回數值檢查）
expr_call_heads <- function(e) {
  if (!is.call(e)) return(character())
  hd <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
  unique(c(hd, unlist(lapply(as.list(e)[-1L], expr_call_heads))))
}

std_ast_funs <- c(
  "+", "-", "*", "/", "^", "pow", "(", "[", ":", "c", "ifelse", "sum", "prod", "inprod",
  "exp", "log", "log1p", "expm1", "sqrt", "abs", "sin", "cos", "tan", "tanh",
  "ilogit", "inv_logit", "expit", "plogis", "logit", "qlogis",
  "phi", "Phi", "iprobit", "pnorm", "probit", "qnorm", "icloglog", "pmax", "pmin"
)

# 檢查式子讀到的估計變數中是否有任何「尚有自由元素未固定」的變數
expr_reads_free_est <- function(cm, exprs) {
  vs <- intersect(unique(unlist(lapply(exprs, all.vars))), cm$est_vars)
  if (length(vs) == 0L) return(FALSE)
  any(vapply(vs, \(w) any(free_mask(cm, w, length(cm$values[[w]]))), logical(1)))
}

# dald 的 tau 恆為 0.5，而且 mu、sigma 不讀未固定的估計變數（目前的 lasso 只收常數的先驗）
is_laplace_prior <- function(cm, k) {
  da <- jaba.graph::ir_dist_args(cm$ir$decls[[k]])
  if (expr_reads_free_est(cm, da)) return(FALSE)
  a <- decl_args(cm, k, cm$values)
  all(a$tau == 0.5)
}

# 精確度與變異數區塊：子宣告是常態，平均不依賴 v，而且 sd^power = c * v[elem]（c 不依賴 v）。
# power = -2：精確度（gamma 先驗）。power = 2：變異數（inv_gamma 先驗）。
# 由 jaba.graph::ir_scale_trait() 看式子的結構；含自訂 R 函數或動態索引時再加數值檢查
is_scale_linear <- function(cm, v, child, power) {
  fam <- cm$families[[child$decl]]
  # power = 1（標準差、ALD 的尺度）：ir_scale_trait() 只認得變異數與精確度，看式子是不是 v 的一次式，再加數值檢查
  if (v %in% all.vars(fam$eta)) return(FALSE)
  if (power == 1) {
    if (!affine_in(fam$scale, v) || !zero_with(fam$scale, v)) return(FALSE)
  } else {
    st <- jaba.graph::ir_scale_trait(fam$scale, v)
    if (!st$ok || !identical(st$kind, if (power == -2) "precision" else "variance")) return(FALSE)
  }
  if (!isTRUE(child$dynamic) && power != 1) {
    if (all(expr_call_heads(fam$scale) %in% std_ast_funs)) {
      rows <- !is.na(child$elem)
      v1 <- cm$values
      v1[[v]][] <- 1
      c1 <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, fam$scale, v1)[rows]^power, error = function(e) NA_real_))
      e1 <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, fam$eta, v1), error = function(e) NA_real_))
      return(all(is.finite(c1)) && all(c1 > 0) && all(is.finite(e1)))
    }
  }
  rows <- !is.na(child$elem)
  for (state in 1:2) {
    values <- jitter_values(cm, cm$values)
    child <- child_at(cm, child, values)
    rows <- !is.na(child$elem)
    values_1 <- values
    values_1[[v]][] <- 1
    c1 <- eval_decl(cm, child$decl, fam$scale, values_1)[rows]^power
    u <- stats::runif(length(values[[v]]), 0.2, 5)
    values_u <- values
    values_u[[v]][] <- u
    lhs <- eval_decl(cm, child$decl, fam$scale, values_u)[rows]^power
    pred <- c1 * u[child$elem[rows]]
    if (!all(is.finite(lhs)) || !all(is.finite(pred)) || any(c1 <= 0)) return(FALSE)
    if (max(abs(lhs - pred)) > 1e-8 * max(abs(lhs))) return(FALSE)
    eta_1 <- eval_decl(cm, child$decl, fam$eta, values_1)
    eta_u <- eval_decl(cm, child$decl, fam$eta, values_u)
    if (!all(is.finite(eta_1)) || !all(is.finite(eta_u)) || max(abs(eta_1 - eta_u)) > 0) return(FALSE)
  }
  TRUE
}

# v 設成 1 時每列的 1 / sd^2（只取讀到 v 的列）。精確度區塊這是 c，變異數區塊這是 1 / c
precision_coef <- function(cm, v, child, values) {
  fam <- cm$families[[child$decl]]
  values[[v]][] <- 1
  s <- eval_decl_short(cm, child$decl, fam$scale, values)
  1 / (if (length(s) == 1L) s else pick(s, used_rows(child$elem)))^2
}

# 讀到 v 的宣告，以及每一列讀的是 v 的哪個元素
child_maps <- function(cm, v, skip = integer()) {
  ir <- cm$ir
  reads <- var_reads(cm, v)
  decl <- ir$row_decl[reads$row]
  out <- lapply(setdiff(sort(unique(decl)), skip), \(k) {
    d <- ir$decls[[k]]
    if (d$type != "stoch") {
      stop(sprintf("jaba: `%s` is read by a deterministic declaration; it has to be read by stochastic ones", v),
        call. = FALSE)
    }
    sub <- reads[decl == k, ]
    if (d$target == v) {
      stop(sprintf("jaba: the prior of `%s` reads `%s` itself; this is not supported", v, v), call. = FALSE)
    }
    if (anyDuplicated(sub$row)) {
      # 索引裡有類別變數（p[item, cls[person]]）：每列讀的元素依目前的類別而定
      elem <- index_elem(cm, k, v, cm$values)
      if (is.null(elem)) {
        # 一列讀好幾個元素（部分給分的步驟 d[item, 1:L]）：記下每列讀的元素，區塊改成以「單位」更新
        return(list(decl = k, target = d$target, var = v, elem = rep(NA_integer_, d$n_rows),
          type = cm$families[[k]]$type, multi = TRUE, row = sub$row - ir$gid0[k], row_elem = sub$elem))
      }
      return(list(decl = k, target = d$target, var = v, elem = elem, type = cm$families[[k]]$type, dynamic = TRUE))
    }
    elem <- rep(NA_integer_, d$n_rows)
    elem[sub$row - ir$gid0[k]] <- sub$elem
    list(decl = k, target = d$target, var = v, elem = elem, type = cm$families[[k]]$type)
  })
  out
}

# 先驗的支撐（MH 轉換用）：優先讀取 jaba.graph::ir_graph_plan() 預算好的靜態支撐域（含截斷界交集與動態界防護）
block_support <- function(cm, k) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "ddirch") return(c(0, 1))
  if (d$dist %in% c("dmnorm", mat_dists)) return(c(-Inf, Inf))
  if (is_cat_dist(d$dist)) return(c(1, ncol(cat_prob_matrix(cm, k, cm$values))))
  tr_v <- cm$graph_plan$transforms[[d$target]]
  if (!is.null(tr_v) && !is.null(tr_v$support)) return(tr_v$support)
  base <- dist_entry(d$dist)$support
  lo <- if (is.na(base[1])) -Inf else base[1]
  hi <- if (is.na(base[2])) Inf else base[2]
  if (d$dist == "dunif") {
    args <- jaba.graph::ir_dist_args(d)
    a <- decl_args(cm, k, cm$values)
    if (!any(all.vars(args$min) %in% cm$est_vars)) lo <- max(lo, min(a$min))
    if (!any(all.vars(args$max) %in% cm$est_vars)) hi <- min(hi, max(a$max))
  }
  if (d$truncated) {
    rhs <- as.list(d$rhs)
    b <- decl_bounds(cm, k, cm$values)
    if (!any(all.vars(rhs$lower_) %in% cm$est_vars)) lo <- max(lo, min(b$lower))
    if (!any(all.vars(rhs$upper_) %in% cm$est_vars)) hi <- min(hi, max(b$upper))
  }
  c(lo, hi)
}

# 線性預測式在 v 上是不是仿射，而且尺度（sd、size）不依賴 v
# 由式子的結構決定（affine_in()、jaba.graph::ir_linear_form()）；含自訂 R 函數或動態索引時再加數值檢查
is_affine <- function(cm, v, child) {
  fam <- cm$families[[child$decl]]
  scale_exprs <- Filter(Negate(is.null), list(fam$scale, fam$size, fam$tau))
  scales_free <- !any(vapply(scale_exprs, \(se) v %in% all.vars(se), logical(1)))
  if (!scales_free || !affine_in(fam$eta, v)) return(FALSE)
  if (!isTRUE(child$dynamic)) {
    lf <- jaba.graph::ir_linear_form(fam$eta, v, env = cm$input_env)
    if (scales_free && lf$ok && lf$single_elem && all(expr_call_heads(fam$eta) %in% std_ast_funs)) {
      coef0 <- suppressWarnings(tryCatch(affine_coef(cm, v, child, cm$values), error = function(e) NULL))
      if (!is.null(coef0) && all(is.finite(coef0$c0)) && all(is.finite(coef0$c1))) {
        s_ok <- all(vapply(scale_exprs, \(se) {
          sv <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, se, cm$values), error = function(e) NA_real_))
          all(is.finite(sv))
        }, logical(1)))
        if (s_ok) return(TRUE)
      }
    }
    if ((!lf$ok || !lf$single_elem) &&
        all(expr_call_heads(fam$eta) %in% std_ast_funs) &&
        all(unlist(lapply(scale_exprs, expr_call_heads)) %in% std_ast_funs)) {
      return(FALSE)
    }
  }
  s <- block_support(cm, defining_decl(cm, v))
  for (state in 1:2) {
    values <- jitter_values(cm, cm$values, include_discrete = TRUE)
    child <- child_at(cm, child, values)
    if (is.null(child$elem)) return(FALSE)
    n <- length(values[[v]])
    rows <- !is.na(child$elem)
    coef <- suppressWarnings(tryCatch(affine_coef(cm, v, child, values), error = function(e) NULL))
    if (is.null(coef) || !all(is.finite(coef$c0)) || !all(is.finite(coef$c1))) return(FALSE)
    # 涵蓋正負兩側（且留在支撐內），避免純量 abs(v) 或 sqrt(v) 造成假陽性或 NaN 當機
    u <- if (is.finite(s[1]) && is.finite(s[2])) {
      stats::runif(n, s[1] + 0.1 * (s[2] - s[1]), s[2] - 0.1 * (s[2] - s[1]))
    } else if (is.finite(s[1]) && s[1] >= 0) {
      s[1] + stats::runif(n, 0.2, 3.0)
    } else if (is.finite(s[2]) && s[2] <= 0) {
      s[2] - stats::runif(n, 0.2, 3.0)
    } else {
      (if (state == 1) -1 else 1) * stats::runif(n, 0.3, 2.5)
    }
    if (is.finite(s[1]) && s[1] < 0 && !is.finite(s[2])) {
      u <- if (state == 1) stats::runif(n, s[1] * 0.8, s[1] * 0.1) else stats::runif(n, 0.3, 2.5)
    }
    values_u <- values
    values_u[[v]][] <- u
    eta_u <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, fam$eta, values_u)[rows], error = function(e) NA_real_))
    pred <- coef$c0 + coef$c1 * u[child$elem[rows]]
    if (!all(is.finite(eta_u)) || !all(is.finite(pred))) return(FALSE)
    if (!same_eta(eta_u, pred, coef$c0)) return(FALSE)
    for (scale_expr in Filter(Negate(is.null), list(fam$scale, fam$size, fam$tau))) {
      s0 <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, scale_expr, values), error = function(e) NA_real_))
      s_u <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, scale_expr, values_u), error = function(e) NA_real_))
      if (!all(is.finite(s0)) || !all(is.finite(s_u)) || max(abs(s0 - s_u)) > 0) return(FALSE)
    }
  }
  TRUE
}

# eta = c0 + c1 * v[elem]：在支撐內取兩個不同點求 c0 與 c1（避免下界 > 0 時把 v 設成 0 跑到定義域外）
affine_coef <- function(cm, v, child, values) {
  fam <- cm$families[[child$decl]]
  rows <- used_rows(child$elem)
  s <- block_support(cm, defining_decl(cm, v))
  t0 <- if (is.finite(s[1]) && is.finite(s[2])) 0.25 * s[1] + 0.75 * s[2] else if (is.finite(s[1]) && s[1] > 0) s[1] + 0.5 else if (is.finite(s[2]) && s[2] < 1) s[2] - 1.5 else 0
  t1 <- if (is.finite(s[1]) && is.finite(s[2])) 0.75 * s[1] + 0.25 * s[2] else t0 + 1
  if (t0 == 0 && t1 == 1) {
    values[[v]][] <- 0
    eta0 <- eval_decl(cm, child$decl, fam$eta, values)
    values[[v]][] <- 1
    eta1 <- eval_decl(cm, child$decl, fam$eta, values)
    eta0 <- pick(eta0, rows)
    return(list(c0 = eta0, c1 = pick(eta1, rows) - eta0))
  }
  values[[v]][] <- t0
  eta0 <- pick(eval_decl(cm, child$decl, fam$eta, values), rows)
  values[[v]][] <- t1
  eta1 <- pick(eval_decl(cm, child$decl, fam$eta, values), rows)
  c1 <- (eta1 - eta0) / (t1 - t0)
  list(c0 = eta0 - c1 * t0, c1 = c1)
}

# 其他估計變數加一點擾動（嚴格留在支撐與 ordered() 錐內，且不漏掉零初值的單側有界變數）
jitter_values <- function(cm, values, include_discrete = FALSE, sd = 0.3, spread = list()) {
  # 截斷界的式子直接求值：檢查它的 expr_entry() 會回頭呼叫這裡
  cm$prog <- NULL
  for (w in cm$est_vars) {
    x <- values[[w]]
    k <- defining_decl(cm, w)
    d <- cm$ir$decls[[k]]
    if (is_discrete_var(cm, w)) {
      if (include_discrete) {
        n_lv <- if (d$dist == "dbern") 2L else ncol(cat_prob_matrix(cm, k, values))
        values[[w]][] <- if (d$dist == "dbern") stats::rbinom(length(x), 1, 0.5) else sample.int(max(2L, n_lv), length(x), TRUE)
      }
      next
    }
    if (d$dist == "ddirch" && length(cm$row_elems[[k]]) > 1) {
      # 每題的機率向量起始值相同，不擾動就看不出讀錯題
      for (e in cm$row_elems[[k]]) {
        u <- x[e] * exp(stats::rnorm(length(e), 0, 0.3))
        values[[w]][e] <- u / sum(u)
      }
      next
    }
    if (d$dist %in% c("ddirch", mat_dists)) next
    s <- elem_support(cm, k)
    lo <- rep_len(sup_side(s, 1), length(x))
    hi <- rep_len(sup_side(s, 2), length(x))
    if (d$truncated) {
      bd <- decl_bounds(cm, k, values)
      e <- cm$elem_of_row[[k]]
      lo[e] <- pmax(lo[e], bd$lower)
      hi[e] <- pmin(hi[e], bd$upper)
    }
    size <- rep_len(spread[[w]] %||% sd, length(x))
    x_new <- vapply(seq_along(x), \(j) {
      sj <- c(lo[j], hi[j])
      uj <- to_free(x[j], sj)
      if (!is.finite(uj)) uj <- 0
      from_free(uj + stats::rnorm(1, 0, size[j]), sj)
    }, numeric(1))
    if (w %in% names(cm$ordered)) {
      ord <- cm$ordered[[w]]
      for (idx in split(seq_along(x_new), ord$slice)) x_new[idx] <- sort(x_new[idx])
    }
    values[[w]][] <- x_new
  }
  enforce_fixed(cm, values)
}

#' @export
print.jaba_cond_plan <- function(x, ...) {
  rows <- lapply(x, \(b) {
    kids <- vapply(c(b$children, b$mvn_children), \(ch) sprintf("%s (%s)", ch$target, ch$type), character(1))
    data.frame(
      block = b$var,
      n = b$n_elem,
      support = sprintf("(%s, %s)", min(sup_side(b$support, 1)), max(sup_side(b$support, 2))),
      children = paste(kids, collapse = ", "),
      update = b$exact %||% b$update
    )
  })
  tab <- do.call(rbind, unname(rows))
  cat("jaba plan: one block per variable\n")
  print(as_cond_table(tab), n = Inf)
  for (g in attr(x, "groups")) cat(group_line(g), "\n", sep = "")
  for (v in names(attr(x, "cut"))) {
    cat(sprintf("cut: %s is drawn without the declaration of %s\n", v, paste(attr(x, "cut")[[v]], collapse = ", ")))
  }
  invisible(x)
}

group_line <- function(g) {
  if (g$kind == "item") return(sprintf("together: %s (one proposal per item, before their own draws)", g$name))
  if (is.null(g$out)) return(sprintf("together: %s", g$name))
  sprintf("marginalized: %s with %s summed out, then %s", g$name, g$out, g$out)
}


# 一列讀到區塊好幾個元素時：同一列讀到的元素連成一個單位（例如一題的所有步驟）。
# 區塊用 MH（Gibbs）或逐座標牛頓（ECM）更新，每次只動每個單位的第 h 個元素，
# 目標函數是單位的總和（先驗加上讀到這個單位的列）
plan_unit_block <- function(cm, v, prior_decl, children) {
  n <- length(cm$values[[v]])
  parent <- seq_len(n)
  find <- function(i) {
    while (parent[i] != i) i <- parent[i]
    i
  }
  for (ch in children) {
    if (!isTRUE(ch$multi)) next
    # 每列的第一個元素和同列的其他元素連在一起。同一組元素會在很多列重複出現，只看不同的配對
    first <- ch$row_elem[match(ch$row, ch$row)]
    new <- which(!duplicated(first * (n + 1) + ch$row_elem) & first != ch$row_elem)
    for (i in new) {
      r <- find(first[i])
      s <- find(ch$row_elem[i])
      if (s != r) parent[s] <- r
    }
  }
  # ordered() 耦合的相鄰元素也合併進同一個單位，避免同時提議後逐元素接受跳出排序錐或破壞細緻平衡
  ord <- cm$ordered[[v]]
  if (!is.null(ord)) {
    for (i in seq_along(ord$lo)) {
      r <- find(ord$lo[i])
      s <- find(ord$hi[i])
      if (s != r) parent[s] <- r
    }
  }
  root <- vapply(seq_len(n), find, integer(1))
  unit <- match(root, unique(root))
  pos <- stats::ave(seq_len(n), unit, FUN = seq_along)
  children <- lapply(children, \(ch) {
    if (isTRUE(ch$multi)) {
      first <- ch$row_elem[!duplicated(ch$row)]
      ch$unit_row <- rep(NA_integer_, length(ch$elem))
      ch$unit_row[unique(ch$row)] <- unit[first]
    } else if (isTRUE(ch$dynamic)) {
      if (max(unit) > 1) {
        stop(sprintf("jaba: `%s` has multiple coupled units and is read through a discrete index", v), call. = FALSE)
      }
      # 只有一個單位：不管讀到哪個元素，每一列都屬於它（ECM 的期望目標用這張表加總）
      ch$unit_row <- rep(1L, length(ch$elem))
    } else {
      ch$unit_row <- unit[ch$elem]
    }
    ch
  })
  sup <- block_support(cm, prior_decl)
  tr_v <- cm$graph_plan$transforms[[v]]
  ord_tr <- if (!is.null(ord) && !is.null(tr_v) && identical(tr_v$kind, "ordered") && !is.finite(sup[2])) {
    lo <- tr_v$info$lower %||% -Inf
    is_log <- logical(n)
    for (pos_b in tr_v$info$blocks) {
      if (is.finite(lo)) is_log[pos_b[1L]] <- TRUE
      if (length(pos_b) > 1L) is_log[pos_b[-1L]] <- TRUE
    }
    list(blocks = tr_v$info$blocks, lower = lo, is_log = is_log)
  }
  list(var = v, prior_decl = prior_decl, n_elem = n, children = children, update = "mh",
    support = sup, ordered_tr = ord_tr, unit = unit, n_unit = max(unit), pos = pos)
}

# 單位區塊每個單位的對數條件密度（不含擴充變數）
unit_logtarget <- function(cm, b, values, rows_ll = NULL) {
  out <- order_penalty(cm, b, values[[b$var]])
  out <- out + sum_by(decl_loglik(cm, b$prior_decl, values), b$unit[cm$elem_of_row[[b$prior_decl]]], b$n_unit)
  for (ch in b$children) {
    ur <- if (isTRUE(ch$dynamic)) {
      ca <- child_at(cm, ch, values)
      if (is.null(ca$elem)) stop(sprintf("jaba: dynamic index on `%s` reads multiple elements per row", b$var), call. = FALSE)
      b$unit[ca$elem]
    } else {
      ch$unit_row
    }
    out <- out + loglik_by(cm, ch$decl, values, ur, b$n_unit)
  }
  out
}
