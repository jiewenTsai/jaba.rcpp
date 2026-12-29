# 仿 luz 的介面：步驟、ctx、回呼 ------------------------------------------------------
#
# luz 把訓練迴圈固定下來，使用者只換其中一步（step）或在固定的時間點掛回呼（callback），
# 兩者都從 ctx 讀寫目前的狀態。這裡照同樣的分工：
#   cond_setup()  把計畫變成一串有名字的步驟（Gibbs 的一次掃描，或 ECM 的一輪）
#   set_step()    用自己寫的函數換掉其中一步；add_step() 多加一步
#   cond_fit()    跑固定的迴圈，在固定的時間點呼叫回呼
# 內建的步驟就是 cond_gibbs() 與 cond_ecm() 跑的那些（R/gibbs.R 的 gibbs_steps()、R/ecm.R 的 ecm_steps()），
# 所以沒有換步驟、沒有回呼時，cond_fit() 和它們的結果完全相同。

#' Set up a fit as a list of named steps
#'
#' [cond_gibbs()] and [cond_ecm()] run a fixed loop over steps that the plan
#' decides. `cond_setup()` shows these steps and lets you change them, in the
#' way `luz::setup()` and `luz::fit()` split a training loop.
#'
#' @details
#' The parts are:
#'
#' * `print()` lists the steps of one Gibbs sweep, or of one ECM pass, in the
#'   order they run, with the conditional each one draws from or maximizes;
#' * [set_step()] replaces the step of a block with your own function,
#'   [add_step()] adds one, and [order_steps()] changes the order;
#' * [cond_fit()] runs the loop and calls your callbacks ([cond_callback()])
#'   at fixed points.
#'
#' Without your own steps and callbacks, `cond_fit()` gives exactly what
#' `cond_gibbs()` or `cond_ecm()` gives with the same seed.
#'
#' @param cm A `jaba_cond` object from [cond_model()].
#' @param method `"gibbs"` or `"ecm"`.
#' @param plan A plan from [cond_plan()].
#' @param ... Settings of the method: any argument of [cond_gibbs()]
#'   (`init`, `monitor`, `rng`, `mh`, `moves`, `collapse`, `chains`, `thin`,
#'   `keep_mean`, `keep_burn`, `progress`) or of [cond_ecm()] (`prior`,
#'   `n_nodes`, `tol`, `init`, `accelerate`, `adaptive`, `max_phases`,
#'   `bounds`, `newton`, `cm_steps`, `collapse`, `saddle`, `analytic`). The number of
#'   iterations goes to [cond_fit()].
#' @return An object of class `jaba_cond_setup`.
#' @examples
#' \dontrun{
#' cm <- cond_model(model, data)
#' s <- cond_setup(cm, "gibbs")
#' s                                   # the steps of one sweep
#' fit <- cond_fit(s, n_iter = 2000, n_burn = 1000)
#'
#' # your own draw of b, a random walk on its full conditional
#' my_b <- function(ctx) {
#'   old <- ctx$values
#'   new <- old
#'   new$b <- old$b + rnorm(length(old$b), 0, 0.3)
#'   ok <- log(runif(length(old$b))) <
#'     cond_log_conditional(ctx, "b", new) - cond_log_conditional(ctx, "b", old)
#'   ctx$values$b[ok] <- new$b[ok]
#' }
#' s2 <- set_step(s, "b", my_b)
#' cond_geweke(s2)                     # is the sweep still correct?
#' }
#' @export
cond_setup <- function(cm, method = c("gibbs", "ecm"), plan = cond_plan(cm), ...) {
  method <- match.arg(method)
  if (!inherits(cm, "jaba_cond")) stop("jaba: `cm` must come from cond_model()", call. = FALSE)
  options <- list(...)
  engine <- if (method == "gibbs") cond_gibbs else cond_ecm
  allowed <- setdiff(names(formals(engine)), c("cm", "plan", "n_iter", "n_burn", "max_iter"))
  bad <- setdiff(names(options), allowed)
  check_engine(cm, method)
  if (length(bad) > 0 || (length(options) > 0 && is.null(names(options)))) {
    stop(sprintf("jaba: unknown setting for method \"%s\": %s (available: %s)", method,
      paste(if (length(bad) > 0) bad else "<unnamed>", collapse = ", "), paste(allowed, collapse = ", ")), call. = FALSE)
  }
  structure(list(cm = cm, plan = plan, method = method, options = options, custom = list()), class = "jaba_cond_setup")
}

#' Replace or add a step
#'
#' `set_step()` puts your function in place of the built-in step of one or
#' more blocks. `add_step()` adds a step and keeps the built-in ones.
#'
#' Your function gets one argument, the context `ctx` (an environment), reads
#' the current state from `ctx$values` (a named list with every variable of
#' the model, the data included) and writes the new values back, as in
#' `ctx$values$b <- ...`. What it returns is ignored. Elements held by `fix()`
#' have their values there, and a change to them is undone. Also in `ctx`:
#'
#' * `ctx$data`: the data and constants given to [cond_model()] (an environment);
#' * `ctx$cm`, `ctx$plan`, `ctx$method`, `ctx$iter`, `ctx$step`;
#' * Gibbs: `ctx$burn` (`TRUE` during burn-in), `ctx$n_iter`, `ctx$n_burn`;
#'   `ctx$memory`, a list that is kept from sweep to sweep, for step sizes;
#'   `ctx$accept <- c(accepted, proposed)` counts proposals, and `fit$accept`
#'   then has their acceptance rate;
#' * ECM: `ctx$weights` (posterior weights, one row per element of the
#'   quadrature variable, one column per node), `ctx$nodes` (the nodes, one
#'   column per dimension; when every person has its own nodes, a matrix with one
#'   row per person, or with several dimensions an array), `ctx$latent`, `ctx$objective`.
#'   These are read-only: the package computes the weights itself before every
#'   iteration, so a step that writes `ctx$weights` stops the fit;
#' * `ctx$log(name, value)` stores a value, returned in `fit$records`;
#' * `ctx$stop <- TRUE` ends the fit after this iteration.
#'
#' What makes a step correct:
#'
#' * Gibbs: the step must leave the full conditional of its variables, given
#'   everything else in `ctx$values`, unchanged (an exact draw, or a
#'   Metropolis–Hastings step). Your steps run before the augmentation
#'   variables are drawn and do not see them, like the built-in MH steps.
#'   Check the whole sweep with `cond_geweke(setup)`.
#' * ECM: the step should not lower the expected complete-data log
#'   likelihood given `ctx$weights`. Check the fit with [cond_check_ecm()].
#'   With your own CM steps persons are not merged (`collapse`) and the grid
#'   is fixed, because your code reads the data as you gave it.
#'
#' @param object A `jaba_cond_setup` from [cond_setup()].
#' @param name Name of the step. For `set_step()` by default also the block
#'   it replaces.
#' @param run A function of `ctx`.
#' @param replaces The blocks (variables) whose built-in steps are dropped.
#' @param about One line that says what the step does (shown by `print()`).
#' @return The changed setup.
#' @export
set_step <- function(object, name, run, replaces = name, about = "your own step") {
  check_setup(object)
  if (!is.function(run) || length(formals(run)) < 1) stop("jaba: `run` must be a function of `ctx`", call. = FALSE)
  if (!is.character(name) || length(name) != 1) stop("jaba: `name` must be one string", call. = FALSE)
  bad <- setdiff(replaces, names(object$plan))
  whole <- intersect(bad, names(held_whole(object$cm)))
  if (length(whole) > 0) stop(sprintf("jaba: fix() holds all elements of `%s`, so there is no step to replace", whole[1]), call. = FALSE)
  if (length(bad) > 0) {
    stop(sprintf("jaba: no block named %s; the blocks are: %s", paste(bad, collapse = ", "),
      paste(names(object$plan), collapse = ", ")), call. = FALSE)
  }
  object$custom[[name]] <- list(name = name, run = run, replaces = as.character(replaces), about = about)
  object
}

#' @rdname set_step
#' @export
add_step <- function(object, name, run, about = "your own step") {
  set_step(object, name, run, replaces = character(), about = about)
}

#' Choose the order of the steps
#'
#' `order_steps()` changes the order in which the steps of a setup run. The steps
#' you name share the places they have now, in the order you give; all others stay
#' where they are.
#'
#' Some steps cannot move. The built-in Gibbs steps that read the augmentation
#' variables have to run after `(augment)`, and the steps that do not read them
#' cannot run in between, because the augmentation variables would then belong to
#' other values. `(joint proposals)` runs before the Metropolis-Hastings steps. A
#' plan with `cut` keeps its order. The function stops with a message in
#' these cases.
#'
#' @param object A setup from [cond_setup()].
#' @param steps Names of steps, from [cond_steps()], in the order you want.
#' @return The changed setup.
#' @examples
#' cm <- cond_model(rt_model("irt", "1pl", intercept = TRUE), cond_simulate(rt_model("irt", "1pl", intercept = TRUE), rt_design(50, 4)))
#' s <- cond_setup(cm, "gibbs")
#' cond_steps(s)
#' cond_steps(order_steps(s, c("b", "theta")))
#' @export
order_steps <- function(object, steps) {
  check_setup(object)
  now <- cond_steps(object)$step
  now <- now[now != "(E)"]
  if (!is.character(steps) || length(steps) < 2 || anyDuplicated(steps)) {
    stop("jaba: `steps` must be two or more names of steps, each once", call. = FALSE)
  }
  bad <- setdiff(steps, now)
  if (length(bad) > 0) {
    stop(sprintf("jaba: no step is named `%s`.%s The steps are: %s", bad[1], did_you_mean(bad[1], now), paste(now, collapse = ", ")), call. = FALSE)
  }
  object$order <- steps
  cond_steps(object)
  object
}

# 使用者的步驟連同次序，交給 gibbs_steps() 與 ecm_steps()
setup_steps <- function(object) if (is.null(object$order)) object$custom else structure(object$custom, order = object$order)

put_in_order <- function(steps, order) {
  if (is.null(order)) return(steps)
  names <- vapply(steps, `[[`, "", "name")
  at <- which(names %in% order)
  # set_step() 之後步驟可能不見了
  order <- order[order %in% names]
  steps[at] <- steps[at][base::order(match(names[at], order))]
  steps
}

# 擴充變數抽好之後，到最後一個用它的步驟為止，中間不能有不看它的步驟
check_order <- function(before, after) {
  name <- \(s) vapply(s, `[[`, "", "name")
  a <- name(before)
  b <- name(after)
  fail <- \(x, why) stop(sprintf("jaba: this order is not possible: `%s` %s", x, why), call. = FALSE)
  mh <- a[vapply(before, \(s) s$update %in% c("mh", "cml") , TRUE)]
  if ("(joint proposals)" %in% b) {
    early <- mh[match(mh, b) < match("(joint proposals)", b)]
    if (length(early) > 0) fail(early[1], "must run after `(joint proposals)`")
  }
  if (!"(augment)" %in% b) return(invisible())
  uses <- a[vapply(before, \(s) s$update %in% c("normal", "coef", "lasso", "mvnormal", "curve", "joint", "marginal"), TRUE)]
  start <- match("(augment)", b)
  early <- uses[match(uses, b) < start]
  if (length(early) > 0) fail(early[1], "reads the augmentation variables, so it must run after `(augment)`")
  last <- max(match(uses, b), start)
  between <- setdiff(b[start:last], c("(augment)", uses))
  if (length(between) > 0) fail(between[1], "cannot run between `(augment)` and the steps that read the augmentation variables")
}

check_setup <- function(object) {
  if (!inherits(object, "jaba_cond_setup")) stop("jaba: `object` must come from cond_setup()", call. = FALSE)
}

#' Run the steps of a setup
#'
#' The loop is fixed. One iteration is one Gibbs sweep, or one ECM pass (the
#' CM steps, then the E step with the objective). Callbacks are called at
#' `on_fit_begin`, then in every iteration at `on_iter_begin`, around every
#' step at `on_step_begin` and `on_step_end`, at `on_iter_end`, and last at
#' `on_fit_end` (where `ctx$fit` holds the result).
#'
#' With `accelerate = TRUE` (the default of [cond_ecm()]) SQUAREM also runs
#' passes from extrapolated values, so the objective seen by a callback can
#' go down between passes. Use `accelerate = FALSE` in [cond_setup()] to
#' watch plain ECM. Two things are not passes and are not shown to
#' callbacks: the fit on the model with free locations that [cond_ecm()]
#' runs first for `prior = "ml"`, and the jump along drifting elements every
#' 25 iterations (`newton = TRUE`). The check for a saddle point at the end
#' (`saddle` in [cond_ecm()]) runs ECM again, so it is left out when there
#' are steps of your own or callbacks.
#'
#' @param object A `jaba_cond_setup` from [cond_setup()], or rules from
#'   [jaba.code::cond_rules()]. Rules are run as the program [jaba.code::cond_code()] writes for
#'   them (plain R, without callbacks); the result also has `code` and
#'   `rules`. Built-in rules on an unchanged graph that [cond_gibbs()] or
#'   [cond_ecm()] already implement are run by those functions.
#' @param n_iter Gibbs: number of kept sweeps (default 2000). ECM: the
#'   largest number of iterations (default 1000).
#' @param n_burn Gibbs: number of burn-in sweeps (default 1000).
#' @param callbacks A callback from [cond_callback()] or a list of them.
#' @return What [cond_gibbs()] or [cond_ecm()] returns, with `records` (the
#'   values stored by `ctx$log()`) when there are callbacks or own steps. With
#'   `chains` above 1 in [cond_setup()] the chains are run one after another,
#'   as in [cond_gibbs()], and `records` is a list with one entry per chain.
#' @export
cond_fit <- function(object, n_iter = NULL, n_burn = NULL, callbacks = list()) {
  if (inherits(object, "jaba_cond_messages")) {
    stop("jaba: a graph needs rules to be run: cond_fit(cond_rules(g, \"gibbs\")), or \"em\", \"ecm\"", call. = FALSE)
  }
  if (inherits(object, "jaba_cond_rules")) {
    if (!requireNamespace("jaba.code", quietly = TRUE)) {
      stop("jaba: install 'jaba.code' to run message graphs or rules", call. = FALSE)
    }
    if (length(callbacks) > 0) stop("jaba: callbacks are not available for rules; the program is in `fit$code`", call. = FALSE)
    kind <- jaba.code::code_rules_kind(object)
    if (!is.null(jaba.code::code_graph_engine(object, if (kind == "sampler") "gibbs" else "ecm"))) {
      if (kind == "sampler") return(cond_gibbs(object, n_iter = n_iter %||% 2000, n_burn = n_burn %||% 1000))
      return(cond_ecm(object, max_iter = n_iter %||% 1000))
    }
    return(jaba.code::code_graph_fit(object, NULL, n_iter = n_iter, n_burn = n_burn))
  }
  check_setup(object)
  if (inherits(callbacks, "jaba_cond_callback")) callbacks <- list(callbacks)
  if (!all(vapply(callbacks, inherits, logical(1), "jaba_cond_callback"))) {
    stop("jaba: `callbacks` must come from cond_callback()", call. = FALSE)
  }
  cm <- object$cm
  o <- object$options
  say_held(cm)
  if (object$method == "gibbs") {
    if (isTRUE(o$collapse)) {
      if (length(object$custom) > 0 || !is.null(object$order) || length(callbacks) > 0) {
        stop("jaba: steps and callbacks are not available with collapse = TRUE", call. = FALSE)
      }
      return(gibbs_collapsed(cm, object$plan, n_iter %||% 2000, n_burn %||% 1000, o$init, check_count(o$chains %||% 1), o))
    }
    o$progress <- o$progress %||% interactive()
    return(gibbs_chains(cm, object$plan, gibbs_settings(cm, o, n_iter, n_burn), o$init, check_count(o$chains %||% 1), setup_steps(object), callbacks))
  }
  fit_from <- function(init, like = NULL) ecm_fit(cm, object$plan, match.arg(o$prior %||% "map", c("map", "ml")), o$n_nodes,
    n_iter %||% 1000, o$tol %||% 1e-8, init, o$accelerate %||% TRUE, o$adaptive, o$max_phases %||% 6, o$bounds,
    o$newton %||% TRUE, o$cm_steps %||% 1, o$collapse %||% TRUE, setup_steps(object), callbacks,
    analytic = o$analytic %||% TRUE, like = like)
  fit <- fit_from(o$init)
  # 鞍點的檢查會重跑 ECM。有自己的步驟或回呼時不做：回呼會看到兩次擬合
  if (length(object$custom) == 0 && is.null(object$order) && length(callbacks) == 0 && !isFALSE(o$saddle)) fit <- ecm_leave_saddle(cm, fit, fit_from)
  fit
}

# ---- 回呼 ---------------------------------------------------------------------

#' Callbacks
#'
#' A callback is a set of functions of `ctx` (see [set_step()]) that
#' [cond_fit()] calls at fixed points of the loop. A callback may read and
#' change `ctx$values`, store values with `ctx$log()` and end the fit with
#' `ctx$stop <- TRUE`.
#'
#' @param name A name for the callback.
#' @param on_fit_begin,on_iter_begin,on_step_begin,on_step_end,on_iter_end,on_fit_end
#'   Functions of `ctx`, or `NULL`.
#' @return An object of class `jaba_cond_callback`.
#' @examples
#' \dontrun{
#' # the path of the item parameters in ECM
#' path <- cond_callback(on_iter_end = function(ctx) ctx$log("b", ctx$values$b))
#' fit <- cond_fit(cond_setup(cm, "ecm", accelerate = FALSE), callbacks = path)
#' matplot(fit$records$b, type = "l")
#' }
#' @export
cond_callback <- function(name = "callback", on_fit_begin = NULL, on_iter_begin = NULL, on_step_begin = NULL,
                          on_step_end = NULL, on_iter_end = NULL, on_fit_end = NULL) {
  hooks <- list(on_fit_begin = on_fit_begin, on_iter_begin = on_iter_begin, on_step_begin = on_step_begin,
    on_step_end = on_step_end, on_iter_end = on_iter_end, on_fit_end = on_fit_end)
  for (h in names(hooks)) {
    if (!is.null(hooks[[h]]) && (!is.function(hooks[[h]]) || length(formals(hooks[[h]])) < 1)) {
      stop(sprintf("jaba: `%s` must be a function of `ctx`", h), call. = FALSE)
    }
  }
  structure(c(list(name = name), hooks), class = "jaba_cond_callback")
}

#' @rdname cond_callback
#' @param every Print every `every` iterations.
#' @export
cond_callback_progress <- function(every = 100) {
  cond_callback("progress", on_iter_end = function(ctx) {
    if (ctx$iter %% every != 0) return(invisible())
    if (ctx$method == "gibbs") {
      cat(sprintf("sweep %d%s\n", ctx$iter, if (ctx$burn) " (burn-in)" else ""))
    } else {
      cat(sprintf("pass %d: objective %.6f\n", ctx$iter, ctx$objective))
    }
  })
}

#' @rdname cond_callback
#' @param vars Variables to store after every iteration (default: every
#'   estimated variable with at most 50 elements). ECM also stores the
#'   objective. The values are in `fit$records`, one row per iteration.
#' @export
cond_callback_history <- function(vars = NULL) {
  cond_callback("history", on_iter_end = function(ctx) {
    keep <- vars %||% Filter(\(v) length(ctx$values[[v]]) <= 50, ctx$cm$est_vars)
    for (v in keep) ctx$log(v, as.vector(ctx$values[[v]]))
    if (ctx$method == "ecm") ctx$log("objective", ctx$objective)
  })
}

#' @rdname cond_callback
#' @details
#' `cond_callback_loglik()` stores the log-likelihood of every Gibbs sweep after the
#' burn-in in `fit$records$loglik`: the sum of the log densities of the observed
#' variables and of the latent ones (`quadrature()` and `enumerate()`), at the values of
#' the sweep. The priors of the parameters are not in it. [cond_marginal_loglik()]
#' gives the marginal one, without the latent variables.
#' @export
cond_callback_loglik <- function() {
  ks <- NULL
  cond_callback("loglik",
    on_fit_begin = function(ctx) {
      need_gibbs(ctx, "cond_callback_loglik()")
      cm <- ctx$cm
      latent <- unlist(cm$latent, use.names = FALSE)
      ks <<- which(vapply(cm$ir$decls, \(d) identical(d$type, "stoch") && (!d$target %in% c(cm$est_vars, cm$held_data) || d$target %in% latent), TRUE))
    },
    on_iter_end = function(ctx) {
      if (!ctx$burn) ctx$log("loglik", sum(vapply(ks, \(k) sum(decl_loglik(ctx$cm, k, ctx$values)), numeric(1))))
    })
}

#' @rdname cond_callback
#' @param time,person,flag As in [cond_person_fit()].
#' @details
#' `cond_callback_person_fit()` computes [cond_person_fit()] while the sampler runs,
#' from every sweep after the burn-in. The persons' speed then does not have to be
#' stored (`monitor`). The table is in `fit$records$person_fit`, one per chain.
#' @export
cond_callback_person_fit <- function(time = "lt", person = "person", flag = 0.95) {
  parts <- limit <- total <- above <- NULL
  n <- 0
  cond_callback("person_fit",
    on_fit_begin = function(ctx) {
      need_gibbs(ctx, "cond_callback_person_fit()")
      parts <<- person_fit_parts(ctx$cm, time, person, "cond_callback_person_fit()")
      limit <<- stats::qchisq(0.95, parts$df)
      total <<- above <<- numeric(length(parts$unit))
      n <<- 0
    },
    on_iter_end = function(ctx) {
      if (ctx$burn) return(invisible())
      s <- parts$statistic(ctx$values)
      total <<- total + s
      above <<- above + (s > limit)
      n <<- n + 1
    },
    on_fit_end = function(ctx) if (n > 0) ctx$records$person_fit <- person_fit_table(parts, total, above, n, flag))
}

need_gibbs <- function(ctx, what) {
  if (ctx$method != "gibbs") {
    stop(sprintf("jaba: %s needs the draws of a Gibbs sampler: cond_fit(cond_setup(cm, \"gibbs\"), callbacks = %s)", what, what), call. = FALSE)
  }
}

# ---- ctx ----------------------------------------------------------------------

new_ctx <- function(cm, plan, method, callbacks = list()) {
  ctx <- new.env(parent = emptyenv())
  ctx$cm <- cm
  ctx$plan <- plan
  ctx$method <- method
  ctx$callbacks <- callbacks
  ctx$data <- cm$input_env
  ctx$iter <- 0L
  ctx$stop <- FALSE
  ctx$records <- list()
  ctx$memory <- list()
  ctx$log <- function(name, value) {
    ctx$records[[name]] <- c(ctx$records[[name]], list(value))
    invisible(NULL)
  }
  class(ctx) <- "jaba_cond_ctx"
  ctx
}

#' @export
print.jaba_cond_ctx <- function(x, ...) {
  cat(sprintf("jaba context (%s), iteration %d", x$method, x$iter))
  if (!is.null(x$step)) cat(sprintf(", step %s", x$step))
  shown <- setdiff(sort(ls(x)), c("callbacks", "records", "log"))
  cat(sprintf("\n  fields: %s\n  functions: log(name, value)\n", paste(shown, collapse = ", ")))
  invisible(x)
}

# Gibbs：在狀態上呼叫回呼。回呼可以改 ctx$values
ctx_call <- function(state, hook) {
  ctx <- state$ctx
  if (is.null(ctx) || length(ctx$callbacks) == 0) return(state)
  before <- state$values
  state$values <- enforce_fixed(ctx$cm, check_values(ctx$cm, before, ctx_hook(ctx, hook, before), hook))
  state
}

# 呼叫每個回呼的 hook，回傳（可能被改過的）值。values 是 NULL 時不動 ctx$values
ctx_hook <- function(ctx, hook, values = NULL) {
  if (!is.null(values)) ctx$values <- values
  for (cb in ctx$callbacks) if (is.function(cb[[hook]])) cb[[hook]](ctx)
  ctx$values
}

# ctx$log() 存下來的值：每次都是同樣長度的數值時疊成向量或矩陣（一列一次），否則保留成 list
ctx_records <- function(ctx) {
  lapply(ctx$records, \(x) {
    if (is.data.frame(x)) return(x)
    n <- lengths(x)
    if (!all(vapply(x, is.numeric, logical(1))) || length(unique(n)) != 1) return(x)
    if (n[1] == 1) unlist(x) else do.call(rbind, x)
  })
}

# 使用者的步驟或回呼改過的值：每個變數的長度不能變，要估計的變數要是有限的數，資料不能動。
# 寫錯的步驟常讓參數一路發散，放著不管的話後面的抽樣會停不下來
check_values <- function(cm, before, after, where) {
  if (identical(before, after)) return(after)
  fail <- function(msg) stop(sprintf("jaba: after `%s`, %s", where, msg), call. = FALSE)
  if (!is.list(after) || !identical(names(before), names(after))) fail("ctx$values no longer has the variables of the model")
  for (v in names(before)) {
    if (identical(before[[v]], after[[v]])) next
    # 整個固定的變數和 fix() 的元素一樣：保持原值
    if (v %in% names(held_whole(cm))) {
      after[[v]] <- before[[v]]
      next
    }
    if (!v %in% cm$est_vars) fail(sprintf("`%s` has changed, but it is data", v))
    if (!is.numeric(after[[v]]) || length(after[[v]]) != length(before[[v]])) {
      fail(sprintf("`%s` has length %d, it must keep length %d", v, length(after[[v]]), length(before[[v]])))
    }
    if (!all(is.finite(after[[v]]))) fail(sprintf("`%s` has values that are missing or not finite", v))
    # 形狀照原來的（使用者常把矩陣寫成向量）
    attributes(after[[v]]) <- attributes(before[[v]])
  }
  after
}

custom_gibbs_step <- function(cm, plan, s) {
  list(name = s$name, update = "custom", vars = s$replaces, about = s$about, run = function(state) {
    ctx <- state$ctx %||% new_ctx(cm, plan, "gibbs")
    ctx$step <- s$name
    ctx$values <- state$values
    ctx$accept <- NULL
    s$run(ctx)
    state$values <- enforce_fixed(cm, check_values(cm, state$values, ctx$values, s$name))
    if (length(ctx$accept) == 2) state$together[[s$name]] <- (state$together[[s$name]] %||% c(0, 0)) + ctx$accept
    state
  })
}

custom_ecm_step <- function(cm, setup, s) {
  list(name = s$name, update = "custom", vars = s$replaces, about = s$about, run = function(values, weights) {
    ctx <- setup$ctx
    ctx$step <- s$name
    ctx$values <- values
    ctx$weights <- weights
    s$run(ctx)
    # 內建的步驟用自己的權重，改了也不會用到：說出來，不要默默忽略
    if (!identical(ctx$weights, weights)) {
      stop(sprintf("jaba: the step `%s` changed `ctx$weights`, but the weights are read-only: the package computes them before every iteration. %s",
        s$name, "Change the model or the values instead"), call. = FALSE)
    }
    enforce_fixed(cm, check_values(cm, values, ctx$values, s$name))
  })
}

# ---- 列出步驟 -------------------------------------------------------------------

#' The steps of a setup
#'
#' @param object A `jaba_cond_setup` from [cond_setup()].
#' @return A data frame with one row per step, in the order they run: `step`
#'   (its name), `update` (the kind of step), `variables` and `about`.
#' @export
cond_steps <- function(object) {
  check_setup(object)
  cm <- object$cm
  if (object$method == "gibbs" && isTRUE(object$options$collapse)) {
    steps <- list(list(name = "(marginal sampler)", update = "collapse",
      vars = setdiff(cm$est_vars, cm$latent$quadrature),
      about = "marginal posterior sampler with quadrature() variables integrated out on a grid"))
  } else if (object$method == "gibbs") {
    steps <- gibbs_steps(cm, gibbs_plan(object$plan, match.arg(object$options$mh %||% "newton", c("newton", "rw"))), setup_steps(object))
  } else if (!is.null(cm$cml)) {
    steps <- list(list(name = "(conditional likelihood)", update = "cml_newton", vars = cm$cml$item_vars))
  } else {
    o <- object$options
    plan <- ald_blocks_numeric(object$plan)
    setup <- keep_seed(ecm_setup(cm, plan, match.arg(o$prior %||% "map", c("map", "ml")), o$n_nodes,
      o$adaptive %||% default_adaptive(cm, plan, o$n_nodes, object$custom), o$analytic %||% TRUE))
    setup$custom <- setup_steps(object)
    blocks <- lapply(plan[setup$params], ecm_filter_block, setup = setup)
    e_step <- list(name = "(E)", update = "E", vars = setup$latent %||% character(),
      about = sprintf("%s (%d nodes)", step_about("ecm", "E"), NROW(setup$nodes)))
    if (!is.null(setup$laplace)) {
      e_step <- list(e_step, list(name = "(Laplace)", update = "laplace", vars = setup$laplace$vars))
      blocks <- laplace_blocks(blocks, setup)
    } else {
      e_step <- list(e_step)
    }
    steps <- c(e_step, ecm_steps(cm, setup, blocks, o$cm_steps %||% 1))
  }
  data.frame(
    step = vapply(steps, `[[`, character(1), "name"),
    update = vapply(steps, `[[`, character(1), "update"),
    variables = vapply(steps, \(s) paste(s$vars, collapse = ", "), character(1)),
    about = vapply(steps, \(s) s$about %||% step_about(object$method, s$update), character(1))
  )
}

#' @export
print.jaba_cond_setup <- function(x, ...) {
  tab <- cond_steps(x)
  cat(sprintf("jaba setup: %s, %d steps%s\n",
    if (x$method == "gibbs") "one Gibbs sweep" else "one ECM pass", nrow(tab),
    if (length(x$custom) > 0) sprintf(" (%d of your own)", length(x$custom)) else ""))
  for (i in seq_len(nrow(tab))) {
    cat(sprintf("%2d. %s  [%s]\n", i, tab$step[i], tab$update[i]))
    cat(paste0("      ", strwrap(tab$about[i], width = 88), collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}

# 每種步驟做什麼，一句話。x 是區塊的元素，「rows」是讀到它的資料列
step_about <- function(method, update) {
  gibbs <- c(
    discrete = "x[i] | rest ~ Categorical: P(x[i] = k) is proportional to prior(k) times the likelihood of the rows that read x[i], at k",
    discrete_joint = "all binary attributes of a unit together: P(profile) is proportional to prior(profile) times the likelihood of the unit's rows",
    dirichlet = "x | rest ~ Dirichlet(alpha + number of units in each category), one draw for each probability vector",
    beta = "x | rest ~ Beta(a + successes, b + failures) over the rows that read it",
    newton = "MH for all elements of a unit (an item, a person) at once: proposal N(u + g / P, 1 / P) from the gradient g and curvature P of the unit's log conditional; runs in 4 sweeps of 5 once burn-in has learned P",
    mh = "random-walk MH on the unconstrained scale, one element at a time; target: prior times the likelihood of the rows that read the element (skipped in the sweeps where the joint proposal has updated it)",
    cml = "random-walk MH, one element at a time; target: conditional likelihood (given the total scores) times prior",
    augment = "augmentation variables given everything: omega ~ Polya-Gamma(size, eta) for logit rows, z ~ N(eta, 1) truncated by y for probit rows, 1 / v ~ InverseGaussian for asymmetric Laplace rows",
    normal = "x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 / sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal rows enter with 1 / sd^2 in place of omega",
    lasso = "as a normal step with prior variance tau2[j] for each element; then 1 / tau2[j] | x ~ InverseGaussian (Laplace prior as a scale mixture)",
    curve = "s and x together, x ~ N(mean0, s^2) read as Z x. First s with x integrated out, one slice step on log(s): with Z' Omega Z = Q diag(l) Q' and g = Q' Z' Omega r, log p(s | rest) = log prior(s) - sum(log(1 + l s^2)) / 2 + sum(g^2 / (l + 1 / s^2)) / 2. Then x | s, rest ~ N(Q (g / q), Q diag(1 / q) Q'), q = l + 1 / s^2. An s that other rows read too keeps its own step",
    mvnormal = "x[i, ] | omega, rest ~ MVN(Q^-1 h, Q^-1): Q = Sigma^-1 + sum(omega c1 c1'), h = Sigma^-1 mu + sum(c1 (kappa - omega c0))",
    gamma = "x | rest ~ Gamma(shape0 + n / 2, rate0 + sum(c r^2) / 2), r = y - mean, over the rows whose precision is c x",
    invgamma = "x | rest ~ InvGamma(shape0 + n / 2, scale0 + sum(r^2 / c) / 2), r = y - mean, over the rows whose variance is c x",
    invwishart = "x | rest ~ InvWishart(df0 + n, S0 + sum(r r')), r = the unit's vector minus its mean",
    wishart = "x | rest ~ Wishart(df0 + n, (S0^-1 + sum(r r'))^-1), r = the unit's vector minus its mean",
    item = "MH for the two parameters of an item at once, without the augmentation variables: proposal N(x + G^-1 g, G^-1) from the gradient g of the log conditional and the Fisher information G at x",
    coef = "x[i, ] | omega, rest ~ MVN(Q^-1 h, Q^-1) for all coefficients of a unit: Q = diag(1 / sd0^2) + sum(omega c1 c1'), h = mean0 / sd0^2 + sum(c1 (kappa - omega c0))",
    scale = "x | rest ~ InvGamma(shape0 + n / 2, scale0 + sum(r^2) / 2) for a variance, InvGamma(shape0 + n, scale0 + sum(r (tau - (r < 0)))) for the scale of asymmetric Laplace rows. A half-t prior is an inverse gamma given an auxiliary variable, which is drawn first",
    joint = "all these blocks | omega, rest ~ MVN(Q^-1 h, Q^-1), one draw",
    marginal = "the first blocks from their normal conditional with the last one summed out: precision Q_xx - Q_xz Q_zz^-1 Q_zx; then the last one given them",
    rescale = "multiply the scale and the residuals of its latent variable by the same number, with the standardized residuals fixed; the number is drawn by slice sampling from the prior of the scale times the likelihood (moves = TRUE)",
    move = "your own group move: the size of the shift is drawn from the priors, because the likelihood does not change",
    link = "one MH step that moves weakly linked groups together with the items they mostly answered (directions found in burn-in; does nothing in other models)",
    moves = "shift or rescale a whole vector together with the change of the other parameters that keeps the likelihood the same; the size of the move is drawn from its exact conditional (moves = TRUE)"
  )
  ecm <- c(
    E = "w[i, q] is proportional to prior(node q) times the likelihood of unit i's rows at node q; the objective is the sum over units of the log of that sum",
    laplace = "w is integrated out: Newton to the mode of w given the parameters, H = the negative second derivative there; the objective gets - log det(H) / 2. V = H^-1 is the uncertainty of w, and every normal density in the steps below gets the expected square g' V g of what w adds to its residual. When rows that are not normal read w or the variable that w moves, the steps also contain the derivative of log det(H): the node weights w[i, q] are changed a little, and the rows that read w get an extra term",
    normal = "closed form: maximizes the expected augmented log likelihood, a weighted least squares with E(omega) and the weights w",
    lasso = "closed form: the normal update followed by soft thresholding (Laplace prior)",
    gamma = "closed form from the expected sum of squared residuals",
    invgamma = "closed form from the expected sum of squared residuals",
    dirichlet = "closed form from the expected counts of each category",
    beta = "closed form from the expected successes and failures",
    mvnormal = "closed form from the expected first and second moments",
    invwishart = "closed form from the expected cross products",
    wishart = "closed form from the expected cross products",
    newton = "one Newton step per element on Q(x) = sum over units and nodes of w[i, q] log p(rows of i | node q, x), plus the log prior for MAP",
    newton_group = "one joint Newton step for the parameters of each unit (an item's slope and intercepts), on the same Q",
    cml_newton = "Newton on the conditional likelihood (given the total scores), times the prior for MAP; no E step"
  )
  out <- (if (method == "gibbs") gibbs else ecm)[update]
  if (is.na(out)) "" else unname(out)
}

# ---- 寫步驟用得到的工具 --------------------------------------------------------------

#' Tools for writing your own step
#'
#' `cond_log_conditional()` gives, for every element of a block, the log of
#' its full conditional density up to a constant: the log prior plus the log
#' likelihood of the rows that read the element (no augmentation variables).
#' It is what a Metropolis–Hastings step needs. For a block whose rows read
#' several elements at once (the step parameters of an item) the values are
#' per unit (item).
#'
#' `cond_draw_pg()` draws Pólya–Gamma variables `PG(size, eta)`.
#'
#' @param ctx The context passed to a step or callback.
#' @param var Name of a block.
#' @param values Values to evaluate at (a list like `ctx$values`).
#' @return A numeric vector.
#' @export
cond_log_conditional <- function(ctx, var, values = ctx$values) {
  b <- ctx$plan[[var]]
  if (is.null(b)) stop(sprintf("jaba: no block named %s", var), call. = FALSE)
  if (!b$update %in% step_kinds || length(b$mvn_children) > 0) {
    stop(sprintf("jaba: cond_log_conditional() is not available for the %s block `%s`", b$update, var), call. = FALSE)
  }
  if (!is.null(b$unit)) unit_logtarget(ctx$cm, b, values) else block_logtarget(ctx$cm, b, values)
}

#' @rdname cond_log_conditional
#' @param size,eta The parameters of the Pólya–Gamma distribution (`size` is
#'   1 for a Bernoulli row, `eta` its linear predictor).
#' @export
cond_draw_pg <- function(size, eta) {
  if (!all(is.finite(eta)) || !all(is.finite(size)) || any(size <= 0)) {
    stop("jaba: cond_draw_pg() needs finite `eta` and positive `size`", call. = FALSE)
  }
  as.vector(.draw_pg(rep_len(as.numeric(size), length(eta)), as.numeric(eta)))
}

#' Draw from a truncated normal distribution
#'
#' The sampler the Gibbs steps use for truncated normal conditionals and for
#' the latent response of a probit row. Standalone code written by
#' `jaba.code::cond_code()` calls it.
#'
#' @param mean,sd Mean and standard deviation before truncation.
#' @param lower,upper Bounds (`-Inf` and `Inf` for none).
#' @return A vector as long as `mean`.
#' @export
cond_draw_tnorm <- function(mean, sd = 1, lower = -Inf, upper = Inf) {
  n <- length(mean)
  as.vector(.draw_tnorm(as.numeric(mean), rep_len(as.numeric(sd), n), rep_len(as.numeric(lower), n), rep_len(as.numeric(upper), n)))
}
