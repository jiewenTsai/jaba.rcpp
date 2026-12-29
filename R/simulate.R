# 依宣告的順序往前模擬：先驗、資料 ------------------------------------------------

#' Forward simulation from the declarations
#'
#' Draws data from a model. There are two ways to call it.
#'
#' With a model from [jaba.graph::jaba_model()] or [rt_model()], and `data` with the
#' design (sizes, index vectors, covariates), it returns the data with the observed
#' variables filled in. `at` gives the true parameter values. A variable that is not
#' in `at` is drawn from its prior, so the persons are new in every call. The
#' result goes straight to [cond_model()].
#'
#' With a compiled model from [cond_model()] it draws the declarations in order
#' and returns the values: `what = "all"` draws the estimated variables from their
#' priors and then the data, `"data"` draws only the observed variables given the
#' current values. With `at` it returns data, as above. The values of a [cond_ecm()]
#' fit hold no persons (they are integrated out), so a `quadrature()` or
#' `enumerate()` variable that still has its starting values is drawn from its prior,
#' with a message.
#'
#' Elements held by `fix()` keep their values, also those of `fix(as_data = TRUE)`.
#'
#' With a [cond_ecm()] fit, `cond_simulate(fit)` returns data of new persons at the
#' estimates. `at` replaces some of them.
#'
#' @param x A model (`jaba_dsl`), a `jaba_cond` object, or a [cond_ecm()] fit.
#' @param values Current values (compiled model only).
#' @param what `"all"` or `"data"` (compiled model only).
#' @param data The design: everything the model reads except the variables to
#'   simulate, for example from [rt_design()]. Observed variables that are already
#'   there are drawn again.
#' @param at A named list of true values. A single number is used for every element.
#' @return A list of values, or, with `data` or `at`, the data list. Its attribute
#'   `truth` is a named list with the value of every unknown variable, persons
#'   included; [cond_recovery()] reads it.
#' @examples
#' set.seed(1)
#' m <- jaba.graph::jaba_model({
#'   b ~ normal(0, 1, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' d <- cond_simulate(m, rt_design(N = 300, J = 4), at = list(b = c(-1, 0, 0, 1)))
#' tapply(d$y, d$item, mean)
#' attr(d, "truth")$b
#' fit <- cond_ecm(cond_model(m, d))
#' cond_recovery(fit, d)
#' @export
cond_simulate <- function(x, values = x$values, what = c("all", "data"), data = NULL, at = NULL) {
  what <- match.arg(what)
  if (inherits(x, "jaba_cond_cml") || inherits(x, "jaba_cond_gibbs")) {
    stop("jaba: cond_simulate() takes a cond_ecm() fit, not this result. Give the model and the values: cond_simulate(fit$cm, at = list(b = ...))",
      call. = FALSE)
  }
  if (inherits(x, "jaba_cond_ecm")) {
    # 擬合的結果：估計值當真值，人重新抽
    true <- x$values[x$setup$params]
    for (v in names(at)) true[[v]] <- at[[v]]
    full <- x$cm$source$data
    for (v in names(data)) full[[v]] <- data[[v]]
    return(simulate_data(x$cm$source$model, full, true))
  }
  if (inherits(x, "jaba_dsl")) {
    # cond_simulate(model, design)：第二個位置就是設計
    if (is.null(data) && !missing(values)) data <- values
    if (is.null(data)) stop("jaba: cond_simulate() needs `data`: the sizes, index vectors and covariates that the model reads", call. = FALSE)
    return(simulate_data(x, data, at %||% list()))
  }
  if (!inherits(x, "jaba_cond")) stop("jaba: cond_simulate() needs a model from jaba_model(), rt_model() or cond_model()", call. = FALSE)
  if (!is.null(data) || !is.null(at)) {
    full <- x$source$data
    for (v in names(data)) full[[v]] <- data[[v]]
    return(simulate_data(x$source$model, full, at %||% list()))
  }
  if (inherits(values, "jaba_cond_ecm")) values <- values$values
  if (!is.list(values)) stop("jaba: `values` must be a named list, like fit$values or list(b = ...)", call. = FALSE)
  if (what == "all") return(simulate_values(x, fill_values(x, values), x$held_data))
  simulate_values(x, fill_values(x, values), c(x$held_data, setdiff(x$est_vars, unset_latent(x, values))))
}

fill_values <- function(cm, values) {
  for (v in setdiff(names(cm$values), names(values))) values[[v]] <- cm$values[[v]]
  values
}

# 積分掉的變數還停在起始值（cond_ecm() 的 values 就是這樣）：那不是任何人的值，重新從先驗抽
unset_latent <- function(cm, values) {
  marked <- intersect(unlist(cm$latent, use.names = FALSE), cm$est_vars)
  rest <- setdiff(cm$est_vars, marked)
  same <- \(v) is.null(values[[v]]) || identical(as.numeric(values[[v]]), as.numeric(cm$values[[v]]))
  moved <- !all(vapply(rest, same, TRUE))
  flat <- \(x) length(x) > 1 && all(x == x[1])
  out <- Filter(\(v) is.null(values[[v]]) || same(v) && (moved || flat(cm$values[[v]])), marked)
  if (length(out) > 0) {
    message(sprintf("jaba: `values` has only starting values of `%s`, so new ones are drawn from the prior", paste(out, collapse = "`, `")))
  }
  out
}

# 照順序抽每個宣告，keep 裡的變數不抽
simulate_values <- function(cm, values, keep = NULL) {
  for (k in cm$decl_order) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch" || d$target %in% keep) next
    values <- put_decl(cm, k, values, decl_simulate(cm, k, values))
    # ordered()：獨立抽樣後沿 axis 排序，正好是限制在遞增集合上的先驗。fix()：固定元素放回原值
    if (d$target %in% names(cm$ordered)) values[[d$target]] <- sort_along(values[[d$target]], cm$ordered[[d$target]]$axis)
    if (d$target %in% names(cm$fixed)) values <- enforce_fixed(cm, values)
  }
  values
}

simulate_data <- function(model, data, at) {
  observed <- observed_statements(model)
  if (length(observed) == 0) stop("jaba: no statement of the model says observed = TRUE, so there is nothing to simulate", call. = FALSE)
  # 模型要有觀測值才能編譯：用原來的，沒有時放合法的數，再依宣告抽
  filled <- data
  for (v in names(observed)) {
    y <- data[[v]]
    filled[[v]] <- if (is.null(y)) placeholder(observed[[v]], v, data) else replace(y, is.na(y), y[!is.na(y)][1])
    data[[v]] <- NULL
  }
  cm <- tryCatch(suppressWarnings(suppressMessages(cond_model(model, filled))), error = function(e) {
    lost <- regmatches(conditionMessage(e), regexec("`([^`]+)` is used before it is defined", conditionMessage(e)))[[1]][2]
    if (is.na(lost) || lost %in% names(data)) stop(e)
    fix <- if (lost %in% c("lt_mean", "lt_sd")) "design$lt_mean <- 3; design$lt_sd <- 0.5 (the mean and sd of the log times)" else
      sprintf("design$%s <- ...", lost)
    stop(sprintf("jaba: the model reads `%s`, and the design does not have it. Add it: %s", lost, fix), call. = FALSE)
  })
  unknowns <- named_vars(cm)
  bad <- setdiff(names(at), unknowns)
  if (length(at) > 0 && (is.null(names(at)) || any(names(at) == ""))) stop("jaba: `at` must be a named list, like list(b = c(-1, 0, 1))", call. = FALSE)
  if (length(bad) > 0) {
    stop(sprintf("jaba: `at`: the model has no unknown variable `%s`.%s The unknowns are %s", bad[1], did_you_mean(bad[1], unknowns),
      paste(unknowns, collapse = ", ")), call. = FALSE)
  }
  values <- cm$values
  for (v in names(at)) {
    n <- length(values[[v]])
    if (!is.numeric(at[[v]]) || anyNA(at[[v]]) || !length(at[[v]]) %in% c(1, n)) {
      stop(sprintf("jaba: `at$%s` must have 1 or %d numbers, without NA", v, n), call. = FALSE)
    }
    values[[v]][] <- as.numeric(at[[v]])
  }
  flat <- vapply(cm$ir$decls, \(d) d$type == "stoch" && d$dist %in% c("dflat", "dhalfflat") && !d$target %in% names(at), logical(1))
  if (any(flat)) {
    v <- cm$ir$decls[[which(flat)[1]]]$target
    stop(sprintf("jaba: `%s` has a flat prior, so it cannot be drawn. Give its value: at = list(%s = ...)", v, v), call. = FALSE)
  }
  values <- suppressWarnings(simulate_values(cm, values, c(names(at), cm$held_data)))
  for (v in cm$est_vars) {
    if (any(!is.finite(values[[v]]))) {
      stop(sprintf("jaba: a draw of `%s` from its prior is not finite; the prior is too wide to simulate from. Give its value: at = list(%s = ...)", v, v),
        call. = FALSE)
    }
  }
  for (v in names(observed)) {
    x <- values[[v]]
    if (any(!is.finite(x))) stop(sprintf("jaba: the simulated `%s` is not finite; check the values in `at` and the priors", v), call. = FALSE)
    data[[v]] <- if (all(x == round(x))) as.integer(x) else as.numeric(x)
    if (!is.null(dim(x))) dim(data[[v]]) <- dim(x)
  }
  if (inherits(data, "jaba_cond_data")) data <- order_data(data)
  attr(data, "truth") <- values[unknowns]
  data
}

# cond_data() 的名稱順序，以及由 lt 算出來的兩個數
order_data <- function(d) {
  if (!is.null(d$lt)) {
    d$lt_mean <- mean(d$lt)
    d$lt_sd <- stats::sd(d$lt)
  }
  first <- c("y", "person", "item", "lt", "person_t", "item_t", "lt_mean", "lt_sd", "N", "J")
  put <- c(intersect(first, names(d)), setdiff(names(d), first))
  keep <- attributes(d)
  out <- unclass(d)[put]
  keep$names <- put
  attributes(out) <- keep
  out
}

# 有 observed = TRUE 的敘述：左邊的名稱與那個敘述
observed_statements <- function(model) {
  st <- Filter(\(s) length(s) == 3 && identical(s[[1]], as.name("~")), model_statements(model))
  st <- Filter(\(s) isTRUE(peel_statement(s[[3]])$call$observed), st)
  target <- vapply(st, \(s) deparse1(if (is.name(s[[2]])) s[[2]] else s[[2]][[2]]), "")
  stats::setNames(st, target)
}

# 觀測變數還沒有值時，用幾列、放什麼。列數看右邊每列一個的索引：a[item]、x
placeholder <- function(s, v, data) {
  e <- peel_statement(s[[3]])$call
  n <- NULL
  walk <- function(e) {
    if (is.name(e)) {
      x <- data[[as.character(e)]]
      if (is.null(dim(x)) && length(x) > 1) n <<- c(n, length(x))
    } else if (is.call(e)) {
      if (identical(e[[1]], as.name("%*%")) && is.name(e[[2]])) {
        n <<- c(n, nrow(data[[as.character(e[[2]])]]))
        return()
      }
      # 索引裡的索引：testlet[item] 的列數是 item 的
      parts <- if (identical(e[[1]], as.name("["))) as.list(e)[-(1:2)] else as.list(e)[-1]
      for (i in seq_along(parts)) if (!identical(parts[[i]], quote(expr = ))) walk(parts[[i]])
    }
  }
  walk(e)
  if (!is.null(e$dim)) n <- prod(eval(e$dim, data, baseenv()))
  dist <- as.character(e[[1]])
  if (length(unique(n)) != 1 || dist %in% c("multi_normal", "dirichlet")) {
    stop(sprintf(paste0("jaba: cannot tell how many rows `%s` has. Put a vector (or matrix) of that size with legal values in `data`, ",
      "compile the model with cond_model(), and call cond_simulate(cm, at = ...)"), v), call. = FALSE)
  }
  n <- unique(n)
  if (dist %in% c("beta", "beta_proportion")) return(rep_len(c(0.4, 0.6), n))
  if (dist %in% c("bernoulli", "binomial")) return(rep_len(0:1, n))
  if (dist == "uniform") return(rep_len(eval(e[[3]], data, baseenv()), n))
  rep_len(c(1, 2, 1), n)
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
