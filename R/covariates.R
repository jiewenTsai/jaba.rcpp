# 讀資料的索引與人的共變數：索引對到哪些變數的哪一維，共變數的長度對不對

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

# 索引有幾個值：模型裡用同一個索引的參數有幾個，就是幾個
index_size <- function(cm, name, x) {
  axes <- index_axes(cm, name)
  if (length(axes) > 0) {
    v <- cm$values[[names(axes)[1]]]
    return(as.integer((dim(v) %||% length(v))[axes[[1]]]))
  }
  if (is.factor(x)) return(nlevels(x))
  if (is.character(x)) return(length(unique(x)))
  as.integer(max(x))
}

# 沒有放在 x[...] 前面的名稱。loop：宣告展開後的列編號，y[i] 就是原來的 y
bare_names <- function(e, loop = character()) {
  if (is.name(e)) return(as.character(e))
  if (!is.call(e)) return(NULL)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
    return(if (length(e) == 3 && is.name(e[[3]]) && as.character(e[[3]]) %in% loop) as.character(e[[2]]))
  }
  unlist(lapply(as.list(e)[-1], bare_names, loop = loop))
}

# cond_model() 收到的共變數 z[person]：名稱是標籤、順序卻不同時停下來；比人數長時說一聲
check_covariates <- function(cm) {
  data <- cm$source$data
  seen <- character()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && length(e) == 3 && is.name(e[[3]])) {
      v <- as.character(e[[2]])
      i <- as.character(e[[3]])
      if (all(c(v, i) %in% names(data)) && !v %in% seen && is.null(dim(data[[v]]))) {
        seen <<- c(seen, v)
        one(v, i)
      }
    }
    for (a in as.list(e)) if (!missing(a)) walk(a)
  }
  one <- function(v, i) {
    axes <- index_axes(cm, i)
    if (length(axes) == 0) return(invisible())
    size <- index_size(cm, i, NULL)
    if (length(data[[v]]) > size) {
      message(sprintf("jaba: `%s` has %d values, and `%s` has %d. The first %d are used, in this order; units without data are not in the model", v,
        length(data[[v]]), i, size, size))
      return(invisible())
    }
    wrong_order(cm, data[[v]], v, names(axes)[1], axes[[1]])
  }
  walk(cm$source$model$expr)
  # 沒有索引的 z：theta ~ normal(g * z, 1, dim = N)，一個元素一個值
  for (d in cm$ir$decls) {
    if (!identical(d$type, "stoch") || !d$target %in% cm$est_vars || is.null(cm$labels[[d$target]])) next
    for (v in setdiff(intersect(unlist(lapply(jaba.graph::ir_dist_args(d), bare_names)), names(data)), seen)) {
      if (is.null(dim(data[[v]])) && length(data[[v]]) == length(cm$values[[d$target]])) wrong_order(cm, data[[v]], v, d$target, 1L)
    }
  }
  invisible()
}

wrong_order <- function(cm, x, name, var, axis) {
  labels <- cm$labels[[var]]
  labels <- if (length(labels) >= axis) labels[[axis]]
  if (is.null(names(x)) || is.null(labels) || identical(names(x), as.character(labels)) || !setequal(names(x), labels)) return(invisible())
  stop(sprintf("jaba: the names of `%s` are the labels of `%s` in another order. Put it in the order of the model, `%s`, ...",
    name, var, paste(utils::head(labels, 3), collapse = "`, `")), call. = FALSE)
}
