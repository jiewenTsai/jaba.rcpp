# cond_lm_test() 的資料：人的共變數有沒有照模型裡的順序，以及兩個觀測變數的列怎麼對。

# expr 裡用資料的索引讀的新資料，z[person]：長度要和 person 的人數相同；有名稱時照標籤排
align_data <- function(cm, expr, data) {
  all_data <- c(cm$source$data, data)
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) %in% names(data)) {
      v <- as.character(e[[2]])
      index <- as.list(e)[-(1:2)]
      for (k in seq_along(index)) {
        i <- index[[k]]
        if (!is.name(i) || !as.character(i) %in% names(all_data)) next
        data[[v]] <<- align_axis(cm, data[[v]], v, k, as.character(i), length(index))
      }
    }
    for (a in as.list(e)) if (!missing(a)) walk(a)
  }
  walk(expr)
  data
}

align_axis <- function(cm, x, name, axis, index, n_axes) {
  axes <- index_axes(cm, index)
  # 沒有參數用這個索引時，不知道應該有幾個
  if (length(axes) == 0) return(x)
  size <- index_size(cm, index, NULL)
  if (is.data.frame(x)) x <- as.matrix(x)
  dims <- dim(x) %||% length(x)
  if (length(dims) != n_axes) return(x)
  if (dims[axis] != size) {
    stop(sprintf("jaba: `%s` has %d values, and `%s` goes from 1 to %d. Give one value for each, in the order of the model%s", name,
      as.integer(dims[axis]), index, size, dropped_hint(cm, index, dims[axis])), call. = FALSE)
  }
  given <- if (is.null(dim(x))) names(x) else dimnames(x)[[axis]]
  if (is.null(given)) return(x)
  v <- names(axes)[1]
  labels <- cm$labels[[v]]
  labels <- if (length(labels) >= axes[[1]]) labels[[axes[[1]]]]
  if (is.null(labels)) {
    # 沒有標籤的模型：名稱是 1 到 n 時當成編號，其他的名稱不看
    labels <- as.character(seq_len(size))
    if (!setequal(given, labels)) return(x)
  }
  if (anyDuplicated(given) || !setequal(given, labels)) {
    stop(sprintf("jaba: the names of `%s` are not the labels of `%s` (for example `%s`). Use unname() if the order is right, or the same names",
      name, index, c(setdiff(labels, given), given[duplicated(given)])[1]), call. = FALSE)
  }
  o <- match(labels, given)
  if (is.null(dim(x))) x[o] else if (axis == 1) x[o, , drop = FALSE] else x[, o, drop = FALSE]
}

# cond_data() 會拿掉沒有任何資料的人：長度比較長多半是這個原因
dropped_hint <- function(cm, index, n) {
  axes <- index_axes(cm, index)
  labels <- cm$labels[[names(axes)[1]]]
  labels <- if (length(labels) >= axes[[1]]) labels[[axes[[1]]]]
  if (is.null(labels) || n <= length(labels)) "" else
    sprintf(" (labels `%s`, `%s`, ...; units without data are not in the model)", labels[1], labels[2])
}

# 宣告 target 右邊的索引（資料裡、放在 [ ] 內、每列一個）
row_indexes <- function(cm, target) {
  data <- cm$source$data
  out <- character()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("["))) {
      v <- unlist(lapply(as.list(e)[-(1:2)], \(a) if (!missing(a)) all.vars(a)))
      out <<- union(out, intersect(v, names(data)))
    }
    for (a in as.list(e)) if (!missing(a)) walk(a)
  }
  for (d in cm$ir$decls) if (identical(d$type, "stoch") && d$target == target) for (a in jaba.graph::ir_dist_args(d)) walk(a)
  Filter(\(v) length(data[[v]]) > 1, out)
}

# item 與 item_t 是同一種索引
same_index <- function(a, b) a == b || a == paste0(b, "_t") || b == paste0(a, "_t")

# 項加在 target 上，裡面讀到另一個觀測變數（lt ~ delta[item] * y）：兩者的列要是同一格。
# 不是時照人和題目對起來，沒有對到的列那一項是 0
pair_rows <- function(cm, target, term, data) {
  own <- row_indexes(cm, target)
  known <- cm$source$data
  others <- setdiff(intersect(bare_names(term), observed_vars(cm)), target)
  replace_names <- list()
  for (o in others) {
    theirs <- row_indexes(cm, o)
    n <- c(length(known[[target]]), length(known[[o]]))
    if (n[1] == n[2] && length(theirs) > 0 && all(vapply(theirs, \(i) any(vapply(own, \(j) identical(as.vector(known[[i]]), as.vector(known[[j]])), TRUE)), TRUE))) next
    to <- vapply(theirs, \(i) c(Filter(\(j) same_index(i, j), own), NA)[1], "")
    by <- own[own %in% to]
    if (length(theirs) == 0 || anyNA(to) || length(by) != length(theirs)) {
      stop(sprintf(paste0("jaba: the rows of `%s` and `%s` are not the same cells, and jaba cannot tell which belong together. ",
        "Give the values of `%s` in the order of `%s`: add = %s ~ delta * x, data = list(x = ...), information = \"observed\""), o, target, o, target, target), call. = FALSE)
    }
    key <- \(v) do.call(paste, c(lapply(v, \(i) as.character(known[[i]])), sep = "\r"))
    from <- key(theirs)
    if (anyDuplicated(from)) {
      stop(sprintf("jaba: `%s` has more than one row for the same %s, so the rows of `%s` cannot be paired with it", o,
        paste(theirs, collapse = " and "), target), call. = FALSE)
    }
    at <- match(key(unname(to)), from)
    if (all(is.na(at))) stop(sprintf("jaba: no row of `%s` has the %s of a row of `%s`", o, paste(theirs, collapse = " and "), target), call. = FALSE)
    row <- fresh_name(cm, paste0(o, "_row"))
    has <- fresh_name(cm, paste0(o, "_seen"))
    data[[row]] <- ifelse(is.na(at), 1L, at)
    data[[has]] <- as.numeric(!is.na(at))
    replace_names[[o]] <- bquote((.(as.name(o))[.(as.name(row))] * .(as.name(has))))
    replace_names[theirs] <- lapply(unname(to), as.name)
    message(sprintf("jaba: `%s` and `%s` have different cells. %d of the %d rows of `%s` have a value of `%s` for the same %s; the term is 0 in the others",
      o, target, sum(!is.na(at)), n[1], target, o, paste(theirs, collapse = " and ")))
  }
  # delta[item] 加在 lt 上、而 item 是作答的索引：換成 item_t
  for (i in setdiff(all.vars(term), c(own, names(replace_names)))) {
    foreign <- i %in% names(known) && any(vapply(setdiff(observed_vars(cm), target), \(o) i %in% row_indexes(cm, o), TRUE))
    j <- Filter(\(j) same_index(i, j), own)
    if (foreign && length(j) == 1 && !identical(as.vector(known[[i]]), as.vector(known[[j]]))) replace_names[[i]] <- as.name(j)
  }
  put <- function(e) {
    if (is.name(e) && nzchar(as.character(e))) return(replace_names[[as.character(e)]] %||% e)
    if (is.call(e)) for (k in seq_along(e)[-1]) if (!identical(e[[k]], quote(expr = ))) e[[k]] <- put(e[[k]])
    e
  }
  list(term = if (length(replace_names) > 0) put(term) else term, data = data)
}

# model = m1：使用者自己寫的項也要對得起來。只檢查，不改
check_pairs <- function(cm, small) {
  for (target in observed_vars(cm)) {
    reads <- \(m) unlist(lapply(m$ir$decls, \(d) if (identical(d$type, "stoch") && d$target == target) lapply(jaba.graph::ir_dist_args(d), bare_names, loop = d$index_names %||% "i")))
    for (o in setdiff(intersect(reads(cm), observed_vars(cm)), c(target, reads(small)))) {
      own <- row_indexes(small, target)
      theirs <- row_indexes(small, o)
      known <- cm$source$data
      ok <- length(known[[o]]) == length(known[[target]]) &&
        all(vapply(theirs, \(i) any(vapply(own, \(j) identical(as.vector(known[[i]]), as.vector(known[[j]])), TRUE)), TRUE))
      if (!ok) {
        stop(sprintf(paste0("jaba: `model` multiplies row by row with `%s` in the declaration of `%s`, and their rows are not the same cells. ",
          "add = %s ~ delta[%s] * %s pairs the rows"), o, target, target, theirs[length(theirs)] %||% "item", o), call. = FALSE)
      }
    }
  }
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
  stop(sprintf("jaba: the names of `%s` are the labels of `%s` in another order. Put it in the order of the model, `%s`, ... Covariates of the persons can also go through cond_data(cov = )",
    name, var, paste(utils::head(labels, 3), collapse = "`, `")), call. = FALSE)
}
