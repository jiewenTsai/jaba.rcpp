# 給定其他積分變數後，條件分配正好是常態的積分變數（作答時間模型的速度）----------------------
#
# 條件是：讀到它的每一列（含先驗）都是常態，平均對所有積分變數是仿射，標準差不讀積分變數。
# 這時適應式格點把它排在最後：尺度矩陣是下三角，節點正好放在條件平均與條件標準差上，3 個節點就是精確的
# 積分（對數邊際概似 2 個就夠，標準誤要 3 個）。cond_ecm(analytic = FALSE) 不用這條規則

# 模型裡哪些積分變數有這個性質。其他積分變數至少留一個在格點上
exact_latent <- function(cm, plan = cond_plan(cm)) {
  latent <- cm$latent$quadrature
  if (length(latent) < 2 || length(cm$latent$sum) > 0 || any(!latent %in% names(plan))) return(character())
  setup <- keep_seed(ecm_setup(cm, plan, "map", 2, TRUE))
  setup$exact_vars %||% character()
}

# 哪些一維常態的積分變數，在給定參數與其他積分變數時是常態，平均是其他積分變數的線性函數，變異數是常數：
# 讀到它的每一列（含先驗）都是常態，平均對所有積分變數是仿射，標準差不讀積分變數。decls 是所有子宣告與先驗
normal_given_rest <- function(cm, parts, decls) {
  latent <- names(parts)
  scalar <- vapply(parts, \(p) !p$discrete && p$block$update %in% c("normal", "mh") && ncol(p$unit_elems) == 1, logical(1))
  linear <- function(k) {
    d <- cm$ir$decls[[k]]
    fam <- cm$families[[k]]
    if (d$truncated || !identical(fam$type, "gauss") || isTRUE(fam$log_response) || any(latent %in% all.vars(fam$scale))) return(FALSE)
    if (!all(expr_call_heads(fam$eta) %in% std_ast_funs)) return(FALSE)
    all(vapply(intersect(latent, all.vars(fam$eta)), \(v) {
      lf <- jaba.graph::ir_linear_form(fam$eta, v, env = cm$input_env)
      lf$ok && lf$single_elem && !any(latent %in% all.vars(lf$c1))
    }, logical(1)))
  }
  reads <- function(k, v) cm$ir$decls[[k]]$target == v || v %in% all.vars(cm$ir$decls[[k]]$rhs)
  Filter(\(v) all(vapply(Filter(\(k) reads(k, v), decls), \(k) linear(k) &&
    all(scalar[vapply(latent, \(w) reads(k, w), logical(1))]), logical(1))), latent[scalar])
}
