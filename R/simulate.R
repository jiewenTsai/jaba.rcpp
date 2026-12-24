# 依宣告的順序往前模擬：先驗、資料 ------------------------------------------------

#' Forward simulation from the declarations
#'
#' Draws stochastic declarations in topological order. `what = "all"` draws
#' the estimated variables from their priors and then the data, `"data"`
#' draws only the observed variables given the current values.
#'
#' @param cm A `jaba_cond` object.
#' @param values Current values.
#' @param what `"all"` or `"data"`.
#' @return Values with the simulated variables filled in.
#' @export
cond_simulate <- function(cm, values = cm$values, what = c("all", "data")) {
  what <- match.arg(what)
  for (k in cm$decl_order) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch") next
    is_param <- d$target %in% cm$est_vars
    if (what == "data" && is_param) next
    values <- put_decl(cm, k, values, decl_simulate(cm, k, values))
    # ordered()：獨立抽樣後沿 axis 排序，正好是限制在遞增集合上的先驗。fix()：固定元素放回原值
    if (d$target %in% names(cm$ordered)) values[[d$target]] <- sort_along(values[[d$target]], cm$ordered[[d$target]]$axis)
    if (d$target %in% names(cm$fixed)) values <- enforce_fixed(cm, values)
  }
  values
}

sort_along <- function(x, axis = NULL) {
  dims <- dim(x) %||% length(x)
  if (length(dims) == 1) return(sort(x))
  axis <- axis %||% length(dims)
  other <- setdiff(seq_along(dims), axis)
  out <- apply(array(x, dims), other, sort)
  out <- aperm(array(out, c(dims[axis], dims[other])), order(c(axis, other)))
  x[] <- as.vector(out)
  x
}
