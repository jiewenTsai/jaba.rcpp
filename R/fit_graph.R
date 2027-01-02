# fit(graph, ecm()) and fit(graph, gibbs()): turn the graph into cond_model(), then hand it to the existing
# algorithms

#' Methods for `fit()`: `ecm()` and `gibbs()`
#'
#' `fit(g, ecm())` gives the posterior mode or the maximum of the likelihood of a graph, `fit(g, gibbs())` draws from its
#' posterior. The graph comes from [jaba.graph::jaba_graph()]. `ecm()` maximises everything that was not integrated out.
#' `gibbs()` draws everything that was not integrated out.
#'
#' A random effect, a variable with one value per group and an unknown sd, is marked in the model: `u ~ normal(0, s, dim = G) |> latent()`.
#' No engine then needs `integrate_out(u)`. `gibbs()` and `nuts()` still draw it, and
#' `predict(f, type = "u")` gives it after every engine.
#'
#' The result works with the functions of jaba.graph (`predict()`, `simulate()`, `anova()`, `AIC()`, `BIC()`,
#' [jaba.graph::reliability()], [jaba.graph::person_fit()], [jaba.graph::smooth_curve()]), with the methods in [jaba-methods]
#' and [jaba-plot], and with other packages: posterior and coda ([jaba-convert]), loo ([jaba-loo]), sandwich and strucchange
#' ([estfun.jaba_cond_ecm]). `f$plan` shows how every variable is updated.
#'
#' @param objective `"map"` keeps the priors of the model. `"ml"` takes away the priors of the parameters that are
#'   maximised; variables that were integrated out keep their distribution.
#' @param integral How to integrate: `NULL` lets jaba choose, or one of [jaba.graph::quadrature()], [jaba.graph::grid()] and
#'   [jaba.graph::laplace()], or a list with a name for each variable.
#' @param init Named list of starting values, or the result of `fit(g, ecm())`. For `gibbs()` also a fit of `variational()` or `nuts()`, a
#'   list with one list of values for each chain, or a result of `gibbs()` for the same graph: the chains then go on where they stopped,
#'   without a new warmup, and the result has the old and the `draws` new draws.
#' @param starts How many starting points. The fit with the highest value is kept, `f$starts` has the value of each, and `print()`
#'   says how many reached the highest. The first start is always the same, or `init`; the others come from `set.seed()`. The
#'   default is 10 for a model with a latent class and no `init`, where one start often ends at a lower maximum, and 1 otherwise.
#'   See the section on latent classes in [jaba.graph::integrate_out()], also for the labels of the classes.
#'   When the answers read both a class and a continuous variable (mixture Rasch, growth mixture), `ecm()` is slow: use `variational()`.
#' @param max_iter Largest number of rounds. In an interactive session an `ecm()` fit that takes longer than 5 seconds shows one line with
#'   the rounds so far; `options(jaba.rcpp.progress_after = Inf)` turns it off.
#' @param m_step Your own M step for some variables, see below.
#' @param draw_step Your own draw for some variables, see below.
#' @param draws,warmup Number of draws that are kept and that are thrown away first, for every chain.
#' @param chains Number of chains. They run one after another and start at different points.
#' @param control Named list of other settings, see below.
#' @param align Logical; if `TRUE` (default), automatically aligns draws across detected posterior symmetries
#'   (label-switching, orthogonal rotation, and factor sign-flipping) via [jaba.graph::align_draws()].
#' @param ... Not used; an unknown argument stops.
#' @return A method for `fit()`.
#'
#' @section Your own M step:
#' `ecm(m_step = list(b = f))` updates `b` with your function in every round. The E step, the other variables, the
#' acceleration, the check of convergence and the standard errors stay as they are. When your step stops too early, that check
#' notices it and goes on. `f(x, target, values, posterior)` returns the new values of the variable:
#' * `x`: its present values.
#' * `target(x)`: the expected log density of each element, prior included, with everything else held.
#' * `values`: the present values of all variables, and the data.
#' * `posterior`: the result of the E step. `nodes` is an array (persons x nodes x dimensions) with the values of the integrated
#'   variables, `weights` a matrix (persons x nodes) with their probabilities.
#'
#' The step may not lower the sum of `target()`; then the fit stops. It must look for the maximum over all values. A constraint
#' belongs in the model, for example with `fix()`. The file
#' `system.file("examples", "m_step.R", package = "jaba.rcpp")` has a complete example, in R and in C++.
#'
#' @section Your own draw:
#' `gibbs(draw_step = list(b = f))` draws `b` with your function, once in every sweep, in place of the built-in draw. The other
#' variables keep their draws. `f(x, target, values)` returns the new values of the variable:
#' * `x`: its present values.
#' * `target(x)`: the log density of each element given everything else, up to a constant; `-Inf` where the density is 0.
#' * `values`: the present values of all variables, and the data.
#'
#' **Your step must leave the distribution given by `target()` unchanged.** gibbs() cannot check this, and a wrong step gives a
#' wrong posterior without a warning. A Metropolis step on another scale needs its Jacobian. Do not tune the step from the draws
#' after the warmup. Take random numbers from R's generator only (`rnorm()`, in C++ `R::rnorm()`), so that `set.seed()` fixes
#' the result.
#'
#' The fit stops when the step returns a wrong number of values, a value that is not finite or where the density is 0, or when
#' an element never moves. For a step of your own, `f$accept` is the share of the sweeps in which an element moved. The group
#' moves (`moves` in `control`) can still move the variable together with others. A step of your own is not available after
#' `condition_out()` or `cut_from()`. The file
#' `system.file("examples", "draw_step.R", package = "jaba.rcpp")` has a complete
#' example, in R and in C++.
#'
#' @section Own steps, also in C++:
#' The variable of a step is a number, a vector or a matrix whose elements have their own univariate prior, `ordered()`
#' included. Discrete variables, vectors of probabilities, covariance matrices, variables with a `multi_normal()` prior and those
#' read by the mean of a `multi_normal()` are refused, and `ecm()` also refuses variables that were integrated out.
#'
#' `target(x)` gives one value per element, so elements can be updated at the same time and accepted one by one. When rows read
#' several elements together (the thresholds of an item, the coefficients in `X %*% b`) or the elements are `ordered()`, it gives
#' one value for each set of such elements, in the order of their first elements: for an items x thresholds matrix one per
#' item. Accept or refuse such a set as a whole. Elements held by `fix()` keep their values, whatever the step returns.
#'
#' The function can be compiled with `Rcpp::cppFunction()` or `Rcpp::sourceCpp()`:
#' `NumericVector f(NumericVector x, Function target, List values)`, for `ecm()` with `List posterior` at the end. `target` can be
#' called from C++. Every number arrives as a double: a plain vector, or a matrix or array (column by column) when the variable
#' has more than one dimension. These are copies, so `x` can be changed in place. Without `integrate_out()`, `posterior` is an
#' empty list in C++ and `NULL` in R.
#'
#' @section Settings of ecm() in control:
#' * `tol` (1e-8): stop when the objective changes by less.
#' * `bounds`: limits for the estimates, `list(guess = c(-9.2, 9.2))`, on the scale of the variable. They help when a maximum
#'   likelihood estimate goes to infinity.
#' * `accelerate` (`TRUE`): SQUAREM extrapolation (Varadhan and Roland, 2008).
#' * `collapse` (`TRUE`): persons with the same answers are computed once. The fit is the same.
#' * `saddle` (`TRUE`): when ECM stops, check that the point is a maximum and go on when it is not.
#' * `newton` (`TRUE`): take Newton steps on the marginal objective when ECM moves slowly.
#' * `cm_steps` (1): Newton steps for a variable without a closed form, per round.
#' * `max_phases` (6): how often the nodes of the persons are placed again.
#' * `analytic` (`TRUE`): use 3 nodes for a variable that is exactly normal given the others, such as speed.
#'
#' @section Settings of gibbs() in control:
#' * `monitor`: names of the variables to store; all by default.
#' * `thin` (1): keep every `thin`-th draw. `draws` counts the draws before thinning.
#' * `keep_mean`: variables whose posterior mean and SD are computed without storing the draws; they are in `f$mean`.
#' * `mh` (`"newton"`): proposals from a normal approximation learned in the warmup. `"rw"` is the random walk only.
#' * `moves` (`TRUE`): also move whole vectors together, such as all abilities and all difficulties.
#' * `keep_burn` (`FALSE`): also store the warmup, for `plot(f, "trace")`.
#' * `progress`: print the progress.
#'
#' @section How ecm() works:
#' Each round computes the weights of the nodes of every person (E step) and then updates the variables one after another (CM
#' steps): in closed form when the conditional distribution is known, by Newton steps otherwise. The objective does not go
#' down. `quadrature()` places the nodes of every person at their own mode; `grid()` uses the same nodes for everybody (Bock and
#' Aitkin, 1981). `f$converged` is `TRUE` only when the objective stopped changing and the point passed the check of
#' `saddle`. It does not say that the highest of several maxima was found, so compare fits from different `init`.
#' That matters most for models with three or more classes.
#'
#' After the fit the objective is computed once more on a finer grid (`f$grid_gap`). A change above 0.1 gives a warning. A
#' likelihood that jumps in an integrated variable, like `step(theta - b)`, stops: use `gibbs()`.
#'
#' The warnings have classes for `withCallingHandlers()`: `jaba_not_converged`, `jaba_boundary` (an estimate on the limit of
#' its range, or without a finite maximum) and `jaba_coarse_grid`.
#'
#' `laplace()` is for the weights of a smooth curve ([jaba.graph::smooth_basis()]) and other vectors with a normal prior that
#' normal, logit or probit rows read as a sum. Estimated together with their SD they would pull it toward 0. Such a vector has
#' at most 1000 elements.
#'
#' Before the nodes are made, `ecm()` works out the size of its largest arrays. Above half of the physical memory it stops and
#' says what needs the space; `options(jaba.memory_limit_gb = 8)` sets another limit in GB, `Inf` none.
#'
#' @section How gibbs() works:
#' Variables with a known conditional distribution are drawn from it, after Polya-Gamma variables (logit) or latent normal
#' responses (probit) are added. The others get Metropolis-Hastings steps, tuned in the warmup. `f$accept` has the acceptance
#' rates. Variables of `integrate_out()` are drawn too, which gives the same posterior of the others; `loo::loo()` and
#' `loo::waic()` then integrate over them. Warnings name the variables whose draws move badly. `set.seed()` makes the
#' draws reproducible. The chains start at scattered points, so that they can find different solutions. When they end in different
#' places, a message names the chains, and `init = f` starts all of them near the fit `f`; R-hat then cannot show other solutions.
#' `f$diagnostics$places` has the place of each chain. `RcppParallel::setThreadOptions()` sets the number of threads; it does not change the result.
#'
#' @section Fixed, ordered and missing values:
#' `|> fix(values)` holds elements at known values (`NA` marks a free element). They are not data for the unknowns of their
#' prior, unless you write `fix(values, as_data = TRUE)`; every fit prints which rule was used. `|> ordered()` multiplies the
#' priors by the condition that the elements increase and does not divide by the probability of the order. A row with a missing
#' response is left out, with a message. A missing covariate needs a distribution, and then only `gibbs()` can be used.
#' @eval support_sections()
#' @references
#' Bock, R. D., and Aitkin, M. (1981). Marginal maximum likelihood estimation of item parameters: Application of an EM
#' algorithm. *Psychometrika*, 46(4), 443-459.
#'
#' Varadhan, R., and Roland, C. (2008). Simple and globally convergent methods for accelerating the convergence of any EM
#' algorithm. *Scandinavian Journal of Statistics*, 35(2), 335-353.
#' @examples
#' \donttest{
#' library(jaba.graph)
#' rasch <- jaba_model({
#'   b ~ normal(0, 3, dim = J)
#'   theta ~ normal(0, 1, dim = N)
#'   y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
#' })
#' d <- expand.grid(person = 1:200, item = 1:5)
#' d <- c(list(y = rbinom(1000, 1, .5), N = 200, J = 5), d)
#' m <- jaba_graph(rasch, d) |> integrate_out(theta)
#' f <- fit(m, ecm())
#' summary(f)
#' fit(m, ecm(objective = "ml", integral = quadrature(41)))
#' s <- fit(jaba_graph(rasch, d), gibbs(draws = 500, warmup = 300, chains = 2))
#' summary(s, pars = "b")
#' }
#' @name graph_methods
NULL

#' @rdname graph_methods
#' @export
ecm <- function(objective = c("map", "ml"), integral = NULL, init = NULL, starts = NULL, max_iter = 1000, m_step = NULL, control = list(), ...) {
  objective <- match.arg(objective)
  jaba.graph::graph_method_dots("ecm", ...)
  jaba.graph::graph_method(
    "ecm", objective, integral,
    list(init = init, starts = starts, max_iter = max_iter, m_step = m_step,
      control = check_control(control, cond_ecm, "ecm()", c("cm", "plan", "prior", "init", "starts", "max_iter", "n_nodes", "adaptive", "m_step"))),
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
gibbs <- function(draws = 2000, warmup = 1000, chains = 4, init = NULL, draw_step = NULL, control = list(), align = TRUE, ...) {
  if ("integral" %in% ...names()) {
    stop("gibbs() has no `integral`: it draws the variables of integrate_out() together with the others", call. = FALSE)
  }
  jaba.graph::graph_method_dots("gibbs", ...)
  jaba.graph::graph_method(
    "gibbs", NULL, NULL,
    list(draws = draws, warmup = warmup, chains = chains, init = init, draw_step = draw_step, align = isTRUE(align),
         control = check_control(control, cond_gibbs, "gibbs()", c("cm", "plan", "n_iter", "n_burn", "init", "chains", "draw_step"))),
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

# control accepts only arguments of the existing functions, and must not set again those that already have a
# name
check_control <- function(control, f, name, taken) {
  if (!is.list(control) || (length(control) > 0L && is.null(names(control)))) stop(sprintf("%s: `control` must be a list with names", name), call. = FALSE)
  ok <- setdiff(names(formals(f)), taken)
  bad <- setdiff(names(control), ok)
  if (length(bad) > 0L) stop(sprintf("%s: `control` has no setting `%s`; it has %s", name, bad[1L], paste(ok, collapse = ", ")), call. = FALSE)
  control
}

fit_graph.jaba_method_ecm <- function(method, g) in_new_words({
  how <- ecm_nodes(jaba.graph::graph_integrals(g, method$integral))
  cm <- graph_cond_model(g, method$integral, standard = TRUE)
  fit <- do.call(cond_ecm, c(list(cm, prior = method$objective, starts = method$args$starts, max_iter = method$args$max_iter, m_step = method$args$m_step),
    if (!is.null(method$args$init)) list(init = graph_init(cm, method$args$init)), how, method$args$control))
  if (is.null(how$adaptive) && is.null(method$args$control$adaptive)) say_grid(fit, g)
  fit
})

# No integration method was written and cond_ecm() used the same nodes for all persons: say so, with the reason
say_grid <- function(fit, g) {
  out <- jaba.graph::graph_with(g, "integrate_out")
  whole <- vapply(out, is_discrete_var, NA, cm = fit$cm)
  if (isTRUE(fit$setup$adaptive) || is.null(fit$setup$n_nodes) || all(whole)) return(invisible())
  why <- if (isTRUE(fit$setup$kinks)) "because the likelihood has a kink" else if (!is.null(fit$setup$bifactor)) "because one variable is inside the other (a bifactor or two-level model)" else
    if (any(whole)) "because discrete and continuous variables are summed out together" else "because nodes for each person did not work here"
  message(sprintf("ecm() uses one grid for everybody, %s: integral = grid().", why))
}

# The messages of cond_ecm() and cond_gibbs() use their own argument names; they are changed to the wording of
# fit(). Replaced in this order
new_words <- c(
  "n_nodes = c\\((\\w+) = (\\d+)\\)" = "integral = list(\\1 = grid(\\2))",
  "adaptive = TRUE" = "integral = quadrature()",
  "adaptive = FALSE" = "integral = grid()",
  "more `n_nodes`" = "more nodes, for example integral = quadrature(41)",
  "fewer `n_nodes`" = "fewer nodes, a smaller n in integral = grid(n) or quadrature(n)",
  "prior = \"(map|ml)\"" = "ecm(\"\\1\")",
  "`n_iter`" = "`draws`",
  "`n_burn`" = "`warmup`",
  "cond_(ecm|gibbs)\\(\\)" = "\\1()",
  "cond_model\\(\\)" = "jaba_graph()"
)

in_new_words <- function(run) {
  say <- function(cond) {
    for (old in names(new_words)) cond$message <- gsub(old, new_words[[old]], cond$message)
    cond
  }
  changed <- \(cond) !identical(say(cond)$message, cond$message)
  # The classes (jaba_not_converged and others) must be kept
  tryCatch(withCallingHandlers(run,
    warning = \(w) if (changed(w)) {
      warning(say(w))
      invokeRestart("muffleWarning")
    },
    message = \(m) if (changed(m)) {
      message(say(m))
      invokeRestart("muffleMessage")
    }), error = \(e) stop(say(e)))
}

fit_graph.jaba_method_gibbs <- function(method, g) in_new_words({
  cm <- graph_cond_model(g, NULL)
  # Drawing a variable and leaving it out of the summary integrates it out. The mark tells loo() and waic() which variables
  # belong to the persons
  out <- Filter(\(v) !is_discrete_var(cm, v), jaba.graph::graph_with(g, "integrate_out"))
  if (length(out) > 0) {
    message(sprintf("gibbs() draws %s together with the other variables: the posterior of the others is the same as with the integral. loo::loo() and loo::waic() integrate over %s.",
      paste0("`", out, "`", collapse = ", "), if (length(out) > 1) "them" else "it"))
  }
  a <- method$args
  if (inherits(a$init, "jaba_cond_gibbs")) {
    old <- attr(a$init, "jaba_graph")
    if (!identical(old[c("model", "data", "actions")], g[c("model", "data", "actions")])) {
      stop("gibbs(init = ) goes on with the chains of a fit of the same graph; this fit is of another graph", call. = FALSE)
    }
    if (length(a$draw_step) > 0) stop("gibbs(init = ) goes on with the steps of that fit, so leave `draw_step` out", call. = FALSE)
    fit <- continue_draws(a$init, a$draws, a$control$progress %||% interactive())
    return(say_chains(if (isTRUE(a$align)) align_fit(fit, g) else fit, g, isTRUE(a$init$diagnostics$started_near), again = TRUE))
  }
  near <- inherits(a$init, "jaba_graph_fit")
  # A fit of ecm() is scattered by its standard errors (fit_starts()); the other methods give draws
  if (near && !inherits(a$init, "jaba_cond_ecm")) {
    a$init <- lapply(jaba.graph::start_from_fit(a$init, g, a$chains), \(v) v[intersect(names(v), cm$est_vars)])
  }
  cuts <- Filter(\(a) a$do == "cut_from", g$actions)
  plan <- if (length(cuts) > 0L) list(plan = cond_plan(cm, cut = stats::setNames(lapply(cuts, `[[`, "from"), vapply(cuts, `[[`, "", "vars"))))
  fit <- do.call(cond_gibbs, c(list(cm, n_iter = a$draws, n_burn = a$warmup, chains = a$chains, init = a$init, draw_step = a$draw_step),
    plan, a$control))
  say_chains(if (isTRUE(a$align)) align_fit(fit, g) else fit, g, near)
})

# Do the chains agree? again: the chains go on, so where they started has been said before
say_chains <- function(fit, g, near, again = FALSE) {
  if (NCOL(fit$draws) == 0L) return(fit)
  report <- jaba.graph::chains_report(fit$draws, fit$chain, "gibbs", g, near = near && !again)
  fit$diagnostics <- list(text = report$text, element = report$element, places = report$places, started_near = near)
  if (!is.null(report)) message(report$text)
  fit
}

# Flips the draws of all chains to the same side; done once more after continue_draws() has appended new draws
align_fit <- function(fit, g) {
  if (length(fit$draws) == 0L) return(fit)
  aligned <- jaba.graph::align_draws(g, fit$draws, chains = fit$chain %||% 1L)
  fit$alignment <- attr(aligned, "alignment")
  attr(aligned, "alignment") <- NULL
  fit$draws <- aligned
  fit
}

# Own nodes for each person (quadrature) or the same set for all persons (grid). In jaba one fit can use only
# one kind
ecm_nodes <- function(how) {
  if (length(how) == 0L) return(list())
  type <- vapply(how, `[[`, "", "name")
  if (all(c("grid", "quadrature") %in% type)) stop("jaba: ecm() uses one kind of nodes for all variables: write grid() or quadrature() for each", call. = FALSE)
  n <- unlist(lapply(how, `[[`, "n_points"))
  c(if (length(n) > 0L) list(n_nodes = n), if (any(c("grid", "quadrature") %in% type)) list(adaptive = "quadrature" %in% type))
}

graph_cond_model <- function(g, integral, standard = FALSE) {
  # The numbers of nodes are given by an argument, the marks of the model hold only the kind
  plain <- lapply(jaba.graph::graph_integrals(g, integral), \(x) if (x$name == "laplace") jaba.graph::laplace() else jaba.graph::quadrature())
  model <- jaba.graph::graph_marked_model(g, if (length(plain) > 0L) plain)
  cml <- jaba.graph::graph_with(g, "condition_out")
  # How many rows were removed has already been printed by fit()
  withCallingHandlers(cond_model(model, g$data, coords = g$coords, cml = if (length(cml) > 0L) cml, standard = standard),
    message = \(m) if (grepl("rows are left out", conditionMessage(m), fixed = TRUE)) invokeRestart("muffleMessage"))
}

# ecm(init = ): a set of starting values, or the maximum of a fit
graph_init <- function(cm, start) {
  if (inherits(start, "jaba_cond_ecm")) start <- start$values
  if (!is.list(start) || is.null(names(start))) stop("`init` must be a list with names, such as list(b = 0), or a fit", call. = FALSE)
  bad <- setdiff(names(start), names(cm$values))
  if (length(bad) > 0L) stop(sprintf("jaba: `init` names `%s`, which is not a variable of the model", bad[1L]), call. = FALSE)
  out <- cm$values
  for (v in names(start)) {
    if (length(start[[v]]) != length(out[[v]])) stop(sprintf("jaba: `init$%s` must have %d values", v, length(out[[v]])), call. = FALSE)
    out[[v]][] <- start[[v]]
  }
  out
}

# Values used by simulate(): for a maximum always the same set, for draws n random ones
fit_values.jaba_cond_ecm <- function(f, n = 1) rep(list(f$values), n)

fit_values.jaba_cond_gibbs <- function(f, n = 1) lapply(sample.int(nrow(f$draws), n, replace = n > nrow(f$draws)), draw_reader(f))

# All variables of draw i. Variables that were not recorded are not given; the starting values must not be used
# in their place
draw_reader <- function(f) {
  index <- draw_index(f$cm, colnames(f$draws))
  start <- enforce_fixed(f$cm, f$cm$values)
  whole <- Filter(\(v) length(setdiff(seq_along(start[[v]]), c(index[[v]]$element, which(is.finite(f$cm$fixed[[v]]))))) == 0L, names(start))
  function(i) {
    for (v in names(index)) start[[v]][index[[v]]$element] <- f$draws[i, index[[v]]$column]
    start[whole]
  }
}

# Values used by predict(): one set per integration node, the weight is the posterior probability of each person
# at that node
fit_worlds.jaba_cond_ecm <- function(f, n = NULL) {
  s <- f$setup
  if (!is.null(s$laplace) || length(f$cm$latent$laplace) > 0L) {
    stop("this result needs the posterior of each person, and laplace() gives only a mode. Fit with ecm(integral = quadrature())", call. = FALSE)
  }
  if (is.null(s$latent)) return(list(n = 1L, values = \(i) f$values, weight = NULL))
  if (!is.null(s$bifactor)) stop("predict() is not available for this kind of model after ecm() yet. Use gibbs()", call. = FALSE)
  weight <- if (is.null(f$posterior)) f$weights else unname(f$posterior)
  eta <- node_values(s)
  parts <- s$parts
  # Persons with exactly the same responses were merged into one row; split them again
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

# predict(method = "wle"): person scores after the maximum; the posterior mean is computed by fit_worlds()
fit_scores.jaba_cond_ecm <- function(f, v, method = "mean") if (method != "mean") person_scores(f, method)

fit_worlds.jaba_cond_gibbs <- function(f, n = NULL) {
  # Every draw needs one computation through the graph, so the mean uses 1000 draws
  keep <- unique(round(seq(1, nrow(f$draws), length.out = min(n %||% 1000, nrow(f$draws)))))
  one <- draw_reader(f)
  list(n = length(keep), values = \(i) one(keep[i]), weight = NULL)
}

# What the engine really did, for plot() to write next to each variable
merged_units <- function(f, n) if (is.null(f$n_patterns)) "" else sprintf("; %d units merged into %d patterns", n, f$n_patterns)

#' @exportS3Method jaba.graph::fit_layers
fit_layers.jaba_cond_gibbs <- function(f) {
  # The step that is really taken is the update after gibbs_plan(): for one that can be sampled exactly the user
  # may still ask for the random walk
  how <- vapply(gibbs_plan(f$plan, f$resume$settings$mh %||% "newton"), function(b) {
    if (!is.null(b$own)) return("drawn: your own step")
    if (b$update %in% c("mh", "cml") || isFALSE(b$conjugate)) return("drawn: Metropolis-Hastings")
    paste0("drawn: exact, ", gsub("_", " ", b$update))
  }, "")
  data.frame(var = names(f$plan), layer = NA_character_, how = unname(how))
}

#' @exportS3Method jaba.graph::fit_layers
fit_layers.jaba_cond_ecm <- function(f) {
  vars <- names(f$plan)
  how <- stats::setNames(rep("one point: maximised", length(vars)), vars)
  how[intersect(names(f$setup$m_step), vars)] <- "one point: your own M step"
  for (v in f$setup$latent) {
    n <- f$n_nodes[v]
    how[v] <- if (v %in% f$setup$laplace$vars) "integrated: a normal at the mode (Laplace)" else
      paste0("integrated", if (length(n) == 1L && !is.na(n)) sprintf(" on %d nodes", n), merged_units(f, f$plan[[v]]$n_elem))
  }
  data.frame(var = vars, layer = NA_character_, how = unname(how))
}
