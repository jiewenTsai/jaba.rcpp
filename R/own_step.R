# 使用者自己的步驟：ecm(m_step = ) 與 gibbs(draw_step = )，R 函數或 Rcpp 編譯的函數 ---------------------

# 交給使用者的值是新的一份：C++ 的 NumericVector 不複製，在原地改 x 會改到引擎手上的值。
# 一律是 double；一維的沒有 dim，二維以上（門檻矩陣）留著 dim，沒有名稱
own_copy <- function(x) {
  if (!is.numeric(x)) return(x)
  out <- as.vector(x) + 0
  if (length(dim(x)) > 1) dim(out) <- dim(x)
  out
}

# target(x)：每個元素（共用單位的區塊是每個單位）的對數密度，其他的值不動。fix() 的元素一直是原值，
# 所以整個單位一起提議、一起接受時也對。density(values) 是引擎的目標
own_target <- function(cm, b, values, density) {
  function(x) {
    if (length(x) != b$n_elem) stop(sprintf("target() of `%s` needs %d values, not %d", b$var, b$n_elem, length(x)), call. = FALSE)
    values[[b$var]][] <- as.numeric(x)
    # 從 C++ 呼叫時，使用者的亂數狀態不能動（src/own_step.cpp）
    .hold_rng(TRUE)
    on.exit(.hold_rng(FALSE))
    as.vector(density(enforce_fixed(cm, values)))
  }
}

# 抽樣用的 target：不在支撐裡、或算不出來的是 -Inf
draw_target <- function(cm, b, values) {
  own_target(cm, b, values, \(values) {
    out <- suppressWarnings(block_target(cm, b, values))
    out[is.na(out)] <- -Inf
    out
  })
}

check_own_list <- function(steps, call, arg) {
  if (!is.list(steps) || is.null(names(steps)) || !all(vapply(steps, is.function, NA))) {
    stop(sprintf("%s: `%s` must be a list of functions with the names of variables, such as list(b = f)", call, arg), call. = FALSE)
  }
  twice <- names(steps)[duplicated(names(steps))]
  if (length(twice) > 0) stop(sprintf("%s: `%s` has two functions for `%s`", call, arg, twice[1]), call. = FALSE)
}

# 把使用者的抽樣步驟放進計畫：區塊當成沒有封閉解的（"mh"），b$own 是使用者的函數，含有它的合併步驟拿掉。
# 能不能用只看計畫
plan_draw_step <- function(cm, plan, draw_step, collapse = FALSE) {
  if (length(draw_step) == 0) return(plan)
  check_own_list(draw_step, "gibbs()", "draw_step")
  no <- \(...) stop("gibbs(): `draw_step` ", sprintf(...), call. = FALSE)
  if (!is.null(cm$cml)) no("is not available after condition_out()")
  if (collapse) no("is not available after integrate_out() of a continuous variable. Take that back with undo(), for example undo(g, theta)")
  if (length(attr(plan, "cut")) > 0) no("is not available after cut_from()")
  for (v in names(draw_step)) {
    b <- plan[[v]]
    if (v %in% names(held_whole(cm))) no("cannot draw `%s`: fix() holds all of it", v)
    if (is.null(b)) no("names `%s`, which is not an unknown of the model.%s The unknowns are: %s", v, did_you_mean(v, names(plan)), paste(names(plan), collapse = ", "))
    if (!b$update %in% c(grid_updates, "curve") || length(b$mvn_children) > 0) {
      no("cannot draw `%s`: it is %s", v, switch(b$update, discrete = , discrete_joint = "discrete", dirichlet = "a vector of probabilities",
        mvnormal = "a vector with a multi_normal() prior", invwishart = , wishart = "a covariance or precision matrix", "read by the mean of a multi_normal()"))
    }
    plan[[v]][c("update", "own")] <- list("mh", draw_step[[v]])
    plan[[v]]$exact <- NULL
  }
  attr(plan, "groups") <- Filter(\(g) !any(c(g$vars, g$out) %in% names(draw_step)), attr(plan, "groups"))
  plan
}

# 使用者的抽樣步驟。f(x, target, values) 回傳新的值。引擎檢查個數、有限、在支撐裡，密度是 0 的值不收。
# accepted / tries 記有動的次數，一次也沒動時 check_moved() 會停
own_draw <- function(cm, b, state) {
  v <- b$var
  now <- state$values[[v]]
  target <- draw_target(cm, b, state$values)
  new <- b$own(own_copy(now), target, lapply(state$values, own_copy))
  if (!is.numeric(new) || length(new) != b$n_elem || !all(is.finite(new))) {
    stop(sprintf("gibbs(): the draw step for `%s` must return %d finite number%s", v, b$n_elem, if (b$n_elem == 1) "" else "s"), call. = FALSE)
  }
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  values <- state$values
  values[[v]][] <- as.numeric(new)
  values <- enforce_fixed(cm, values)
  x <- as.vector(values[[v]])
  bad <- free & (x <= sup_side(b$support, 1) | x >= sup_side(b$support, 2))
  if (!any(bad)) {
    unit <- b$unit %||% seq_len(b$n_elem)
    bad <- free & !is.finite(target(x))[unit]
    # 起點的密度可以是 0：還沒離開的不算錯
    if (any(bad)) bad <- bad & is.finite(target(now))[unit]
  }
  if (any(bad)) {
    e <- which(bad)[1]
    stop(sprintf("gibbs(): the draw step for `%s` returned %s = %s, where the density is 0", v, elem_names(v, b$n_elem, cm)[e], format(x[e])), call. = FALSE)
  }
  state$accepted[[v]] <- state$accepted[[v]] + (x != as.vector(now))
  state$tries[[v]] <- state$tries[[v]] + free
  state$values <- values
  state
}
