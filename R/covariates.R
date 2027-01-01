# Indices that read data and covariates of persons: which dimension of which variables an index belongs to, and
# whether the length of a covariate is right

# Which estimated variables are read with the index by, and on which axis: a[item] gives list(a = 1),
# L[item, dim] gives list(L = 1)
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

# Number of values of an index: as many as there are parameters in the model that use the same index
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

# Names that do not stand in front of the brackets in x[...]. loop: the row number after the declaration is
# expanded, y[i] is the original y
bare_names <- function(e, loop = character()) {
  if (is.name(e)) return(as.character(e))
  if (!is.call(e)) return(NULL)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
    return(if (length(e) == 3 && is.name(e[[3]]) && as.character(e[[3]]) %in% loop) as.character(e[[2]]))
  }
  unlist(lapply(as.list(e)[-1], bare_names, loop = loop))
}

# Covariates z[person] received by cond_model(): stops when the names are the labels but in another order; gives
# a message when the covariate is longer than the number of persons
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
  # z without an index: theta ~ normal(g * z, 1, dim = N), one value per element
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
