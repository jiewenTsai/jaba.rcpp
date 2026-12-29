# fit(圖, ecm()) 和 fit(圖, gibbs())：把圖轉成 cond_model()，再交給現有的演算法

#' Methods of jaba for `fit()`
#'
#' `fit(g, ecm())` gives the posterior mode or the maximum of the likelihood of a graph, `fit(g, gibbs())` draws from its
#' posterior. Both need a graph from [jaba.graph::jaba_graph()].
#'
#' `ecm()` maximises everything that was not integrated out. `gibbs()` draws everything that was not integrated out.
#'
#' @param objective `"map"` keeps the priors of the model. `"ml"` takes away the priors of the parameters that are
#'   maximised; variables that were integrated out keep their distribution.
#' @param integral How to integrate: `NULL` lets jaba choose, or one of [jaba.graph::quadrature()], [jaba.graph::grid()] and
#'   [jaba.graph::laplace()], or a list with a name for each variable.
#' @param start Named list of starting values, or a fit.
#' @param max_iter Largest number of rounds.
#' @param draws,warmup Number of draws that are kept and that are thrown away first, for every chain.
#' @param chains Number of chains.
#' @param control Named list of other arguments of [cond_ecm()] or [cond_gibbs()].
#' @param align Logical; if `TRUE` (default), automatically aligns draws across detected posterior symmetries
#'   (label-switching, orthogonal rotation, and factor sign-flipping) via [jaba.graph::align_draws()].
#' @param ... Not used. `gibbs()` has no `objective`, and stops when you give one.
#' @return A method for `fit()`.
#' @examples
#' \donttest{
#' library(jaba.graph)
#' rasch <- jaba_model({
#'   b ~ normal(0, 3, dim = J)
#'   theta ~ normal(0, 1, dim = N)
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' d <- expand.grid(person = 1:200, item = 1:5)
#' d <- c(list(y = rbinom(1000, 1, .5), N = 200, J = 5), d)
#' m <- jaba_graph(rasch, d) |> integrate_out(theta)
#' fit(m, ecm())
#' fit(m, ecm(objective = "ml", integral = quadrature(41)))
#' }
#' @name graph_methods
NULL

#' @rdname graph_methods
#' @export
ecm <- function(objective = c("map", "ml"), integral = NULL, start = NULL, max_iter = 1000, control = list()) {
  objective <- match.arg(objective)
  jaba.graph::graph_method(
    "ecm", objective, integral,
    list(start = start, max_iter = max_iter, control = check_control(control, cond_ecm, "ecm()", c("cm", "prior", "init", "max_iter", "n_nodes", "adaptive"))),
    capabilities = list(
      mode = "point",
      supports_actions = c("integrate_out", "profile_out", "condition_out"),
      supports_crossed_mixed = FALSE,
      requires_gllvam = FALSE,
      max_d_theta = Inf,
      max_C = Inf,
      max_dim_h = Inf,
      supports_fix_integrated = FALSE,
      has_marginal_lik = TRUE
    )
  )
}

#' @rdname graph_methods
#' @export
gibbs <- function(draws = 2000, warmup = 1000, chains = 4, start = NULL, integral = NULL, control = list(), align = TRUE, ...) {
  jaba.graph::graph_method_dots("gibbs", ...)
  jaba.graph::graph_method(
    "gibbs", NULL, integral,
    list(draws = draws, warmup = warmup, chains = chains, start = start, align = isTRUE(align),
         control = check_control(control, cond_gibbs, "gibbs()", c("cm", "plan", "n_iter", "n_burn", "init", "chains", "collapse", "n_nodes"))),
    capabilities = list(
      mode = "mcmc",
      supports_actions = c("integrate_out", "condition_out", "cut_from"),
      supports_crossed_mixed = TRUE,
      requires_gllvam = FALSE,
      max_d_theta = Inf,
      max_C = Inf,
      max_dim_h = Inf,
      supports_fix_integrated = TRUE,
      has_marginal_lik = FALSE
    )
  )
}

# control 只收現有函數的引數，而且不能重複設定已經有名稱的那幾個
check_control <- function(control, f, name, taken) {
  if (!is.list(control) || (length(control) > 0L && is.null(names(control)))) stop(sprintf("%s: `control` must be a list with names", name), call. = FALSE)
  ok <- setdiff(names(formals(f)), taken)
  bad <- setdiff(names(control), ok)
  if (length(bad) > 0L) stop(sprintf("%s: `control` has no setting `%s`; it has %s", name, bad[1L], paste(ok, collapse = ", ")), call. = FALSE)
  control
}

fit_graph.jaba_method_ecm <- function(method, g) in_new_words({
  how <- ecm_nodes(jaba.graph::graph_integrals(g, method$integral))
  cm <- graph_cond_model(g, method$integral)
  fit <- do.call(cond_ecm, c(list(cm, prior = method$objective, max_iter = method$args$max_iter),
    if (!is.null(method$args$start)) list(init = graph_start(cm, method$args$start)), how, method$args$control))
  if (is.null(how$adaptive) && is.null(method$args$control$adaptive)) say_grid(fit, g)
  fit
})

# 沒寫積分方法，而 cond_ecm() 用了所有人同一組節點：說出來和原因
say_grid <- function(fit, g) {
  out <- jaba.graph::graph_with(g, "integrate_out")
  whole <- vapply(out, is_discrete_var, NA, cm = fit$cm)
  if (isTRUE(fit$setup$adaptive) || is.null(fit$setup$n_nodes) || all(whole)) return(invisible())
  why <- if (isTRUE(fit$setup$kinks)) "because the likelihood has a kink" else if (!is.null(fit$setup$bifactor)) "because one variable is inside the other (a bifactor or two-level model)" else
    if (any(whole)) "because discrete and continuous variables are summed out together" else "because nodes for each person did not work here"
  message(sprintf("ecm() uses one grid for everybody, %s: integral = grid().", why))
}

# cond_ecm() 和 cond_gibbs() 的訊息用的是它們自己的引數名稱，換成 fit() 的寫法
in_new_words <- function(run) {
  say <- function(x) {
    x <- gsub("n_nodes = c\\((\\w+) = (\\d+)\\)", "integral = list(\\1 = grid(\\2))", x)
    x <- gsub("adaptive = TRUE", "integral = quadrature()", x, fixed = TRUE)
    x <- gsub("adaptive = FALSE", "integral = grid()", x, fixed = TRUE)
    x <- gsub("`init`", "`start`", x, fixed = TRUE)
    x <- gsub("cond_ecm()", "ecm()", x, fixed = TRUE)
    x <- gsub("cond_gibbs()", "gibbs()", x, fixed = TRUE)
    gsub("cond_model()", "jaba_graph()", x, fixed = TRUE)
  }
  tryCatch(withCallingHandlers(run,
    warning = \(w) if (!identical(new <- say(conditionMessage(w)), conditionMessage(w))) {
      warning(new, call. = FALSE)
      invokeRestart("muffleWarning")
    },
    message = \(m) if (!identical(new <- say(conditionMessage(m)), conditionMessage(m))) {
      message(new, appendLF = FALSE)
      invokeRestart("muffleMessage")
    }), error = \(e) {
      if (identical(new <- say(conditionMessage(e)), conditionMessage(e))) stop(e)
      stop(new, call. = FALSE)
    })
}

fit_graph.jaba_method_gibbs <- function(method, g) in_new_words({
  cm <- graph_cond_model(g, method$integral)
  # 積掉的連續變數留在外面，只抽剩下的
  collapse <- !all(vapply(jaba.graph::graph_with(g, "integrate_out"), is_discrete_var, NA, cm = cm))
  cuts <- Filter(\(a) a$do == "cut_from", g$actions)
  plan <- if (length(cuts) > 0L) list(plan = cond_plan(cm, cut = stats::setNames(lapply(cuts, `[[`, "from"), vapply(cuts, `[[`, "", "vars"))))
  how <- ecm_nodes(jaba.graph::graph_integrals(g, method$integral))
  a <- method$args
  fit <- do.call(cond_gibbs, c(list(cm, n_iter = a$draws, n_burn = a$warmup, chains = a$chains, init = if (!is.null(a$start)) graph_start(cm, a$start), collapse = collapse),
    plan, how["n_nodes"[!is.null(how$n_nodes)]], a$control))
  if (isTRUE(a$align) && !is.null(fit$draws) && nrow(fit$draws) > 0L && ncol(fit$draws) > 0L) {
    chain_arg <- if (!is.null(fit$chain)) fit$chain else (fit$n_chains %||% 1L)
    aligned <- jaba.graph::align_draws(g, fit$draws, chains = chain_arg)
    al <- attr(aligned, "alignment")
    attr(aligned, "alignment") <- NULL
    fit$draws <- aligned
    fit$alignment <- al
  }
  fit
})

# 每人自己的節點（quadrature）或所有人同一組（grid）。jaba 一次擬合只能選一種
ecm_nodes <- function(how) {
  if (length(how) == 0L) return(list())
  type <- vapply(how, `[[`, "", "name")
  if (any(vapply(how, \(x) !is.null(x$nodes), NA))) stop("jaba: grid(nodes = ) is not available in ecm(); give the number of nodes: grid(61)", call. = FALSE)
  if (all(c("grid", "quadrature") %in% type)) stop("jaba: ecm() uses one kind of nodes for all variables: write grid() or quadrature() for each", call. = FALSE)
  n <- unlist(lapply(how, `[[`, "n"))
  c(if (length(n) > 0L) list(n_nodes = n), if (any(c("grid", "quadrature") %in% type)) list(adaptive = "quadrature" %in% type))
}

graph_cond_model <- function(g, integral) {
  # 節點數用引數給，模型的標記只寫種類
  plain <- lapply(jaba.graph::graph_integrals(g, integral), \(x) if (x$name == "laplace") jaba.graph::laplace() else jaba.graph::quadrature())
  model <- jaba.graph::graph_marked_model(g, if (length(plain) > 0L) plain)
  cml <- jaba.graph::graph_with(g, "condition_out")
  # 拿掉幾列已經由 fit() 印過
  withCallingHandlers(cond_model(model, g$data, coords = g$coords, cml = if (length(cml) > 0L) cml),
    message = \(m) if (grepl("rows are left out", conditionMessage(m), fixed = TRUE)) invokeRestart("muffleMessage"))
}

graph_start <- function(cm, start) {
  if (inherits(start, "jaba_cond_ecm")) start <- start$values
  bad <- setdiff(names(start), names(cm$values))
  if (length(bad) > 0L) stop(sprintf("jaba: `start` names `%s`, which is not a variable of the model", bad[1L]), call. = FALSE)
  out <- cm$values
  for (v in names(start)) {
    if (length(start[[v]]) != length(out[[v]])) stop(sprintf("jaba: `start$%s` must have %d values", v, length(out[[v]])), call. = FALSE)
    out[[v]][] <- start[[v]]
  }
  out
}

# simulate() 用的值：最大值是同一組，抽樣是隨機的 n 次
fit_values.jaba_cond_ecm <- function(f, n = 1) rep(list(f$values), n)

fit_values.jaba_cond_gibbs <- function(f, n = 1) lapply(sample.int(nrow(f$draws), n, replace = n > nrow(f$draws)), draw_reader(f))

# 第 i 次抽樣的所有變數。沒有記下來的變數不給，不能用起始值代替
draw_reader <- function(f) {
  index <- draw_index(f$cm, colnames(f$draws))
  start <- enforce_fixed(f$cm, f$cm$values)
  whole <- Filter(\(v) length(setdiff(seq_along(start[[v]]), c(index[[v]]$element, which(is.finite(f$cm$fixed[[v]]))))) == 0L, names(start))
  function(i) {
    for (v in names(index)) start[[v]][index[[v]]$element] <- f$draws[i, index[[v]]$column]
    start[whole]
  }
}

# predict() 用的值：每個積分節點是一組，權重是每個人在那個節點的後驗機率
fit_worlds.jaba_cond_ecm <- function(f) {
  s <- f$setup
  if (!is.null(s$laplace) || length(f$cm$latent$laplace) > 0L) {
    stop("this result needs the posterior of each person, and laplace() gives only a mode. Fit with ecm(integral = quadrature())", call. = FALSE)
  }
  if (is.null(s$latent)) return(list(n = 1L, values = \(i) f$values, weight = NULL))
  if (!is.null(s$bifactor) || !is.null(s$ctx)) stop("predict() is not available for this kind of model after ecm() yet. Use gibbs()", call. = FALSE)
  weight <- if (is.null(f$posterior)) f$weights else unname(f$posterior)
  eta <- node_values(s, if (is.null(s$freq)) nrow(weight) else max(s$pattern))
  parts <- s$parts %||% list(list(var = s$latent, cols = seq_len(dim(eta)[3L])))
  # 作答完全相同的人合成一列，拆回來
  row <- s$pattern %||% seq_len(nrow(weight))
  if (nrow(weight) != length(row)) weight <- weight[row, , drop = FALSE]
  for (p in parts) if (length(f$values[[p$var]]) != nrow(weight) * length(p$cols)) {
    stop(sprintf("predict() is not available after ecm() when `%s` does not have one row per person yet. Use gibbs()", p$var), call. = FALSE)
  }
  unit <- lapply(parts, \(p) rep(seq_len(nrow(weight)), length(p$cols)))
  names(unit) <- vapply(parts, `[[`, "", "var")
  list(n = ncol(weight), weight = weight, unit = unit, values = \(i) {
    out <- f$values
    for (p in parts) out[[p$var]][] <- eta[row, i, p$cols]
    out
  })
}

# 先積掉再抽樣（collapse）時，每個人的平均和標準差已經算好，沒有抽樣
fit_scores.jaba_cond_gibbs <- function(f, v) {
  if (is.null(f$eap) || !v %in% f$cm$latent$quadrature || v %in% names(draw_reader(f)(1L))) return(NULL)
  if (length(f$cm$latent$quadrature) != 1L || length(f$eap) != length(f$cm$values[[v]])) return(NULL)
  data.frame(mean = as.vector(f$eap), sd = as.vector(f$psd))
}

fit_worlds.jaba_cond_gibbs <- function(f) {
  # 每一次抽樣都要順著圖算一次，所以平均取 1000 次
  keep <- unique(round(seq(1, nrow(f$draws), length.out = min(1000, nrow(f$draws)))))
  one <- draw_reader(f)
  list(n = length(keep), values = \(i) one(keep[i]), weight = NULL)
}
