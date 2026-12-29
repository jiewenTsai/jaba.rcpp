# ECM：用和 Gibbs 同一份計畫，求邊際最大概似（或事後眾數） ------------------------

#' ECM with Gauss–Hermite quadrature
#'
#' If the model marks one variable with `|> quadrature()`, that variable is
#' integrated out with Gauss–Hermite quadrature (Bock and Aitkin, 1981) and
#' the other blocks maximize the marginal likelihood (`prior = "ml"`) or the
#' marginal posterior (`prior = "map"`). Without a quadrature variable every
#' block is maximized jointly (a posterior mode under `"map"`).
#'
#' Each iteration computes the node weights of every person once (E-step),
#' then updates the blocks in plan order (CM steps):
#'
#' * a `"normal"` block maximizes a quadratic lower bound of the expected
#'   complete-data log likelihood. For a logit child the bound comes from the
#'   Pólya–Gamma mean `E[omega] = n tanh(eta / 2) / (2 eta)` at the current
#'   value, which touches the logistic log likelihood there (an MM step). For a
#'   probit child it is the EM step with the Albert–Chib latent mean. A normal
#'   child gives the exact quadratic. The maximizer is clamped to the prior's
#'   truncation bounds.
#' * a `"gamma"` block (a precision with a gamma prior) is set to the exact
#'   maximizer of the expected objective, `(shape - 1) / rate` under `"map"` or
#'   `shape / rate` under `"ml"`, with the residuals averaged over the nodes. An
#'   `"invgamma"` block (a variance) is set to `rate / (shape + 1)` or
#'   `rate / shape`.
#' * an `"mh"` block takes elementwise Newton steps (`cm_steps`, 1 by default) on the expected
#'   objective, each kept only if it increases the objective.
#'
#' If one element of the ability's prior mean is held with `fix()` (the
#' reference group of a multiple-group model), `prior = "ml"` first runs with
#' that element free and then shifts the solution back, which leaves the
#' likelihood unchanged (parameter expansion, Liu, Rubin and Wu, 1998). With the
#' element held, EM moves very slowly along that shift.
#'
#' So every CM step increases the expected objective, and the marginal
#' objective never decreases (generalized EM). [cond_check_ecm()] tests this.
#'
#' With `accelerate = TRUE` the iterations are wrapped in SQUAREM (Varadhan and
#' Roland, 2008). One ECM iteration is a map F. From x it takes two plain steps,
#' F(x) and F(F(x)), and extrapolates along their differences on the
#' unconstrained scale of each block (log or logit of the prior support), so
#' the extrapolated point never leaves the support. The extrapolated step is
#' kept only if the objective after it is at least that of the two plain
#' steps; otherwise the two plain steps are kept. So the objective trace still
#' never decreases. SQUAREM needs no derivatives.
#'
#' Before the quadrature grid is built, the main arrays are sized at 8 bytes
#' per number: the unit-by-node weights, the unit-by-node-by-dimension node
#' array, and the row-by-node log likelihood of the largest child. If the sum
#' exceeds half of the physical memory (macOS `hw.memsize`, Linux `MemTotal`),
#' `cond_ecm()` stops with a message instead of exhausting memory.
#' `options(jaba.memory_limit_gb = )` sets another limit in GB; `Inf`
#' turns the check off.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param prior `"map"` keeps the priors of the blocks, `"ml"` drops them
#'   (truncation bounds are kept).
#' @param n_nodes Number of Gauss–Hermite nodes: one number for every dimension, or one per
#'   integrated variable, by name, like `c(theta = 41, zeta = 3)`. The default for one
#'   variable is 15 on an adaptive grid and 61 on a fixed grid; for two dimensions it is
#'   9 per dimension and for more 5. When the likelihood has a kink in the integrated
#'   variable (`asymmetric_laplace()`, `min(t1 - b1, t2 - b2)`, `max()`, `abs()`), the grid
#'   is fixed and dense: 121 for one variable, 21 per dimension for two.
#'   `quadrature(points = )` in the model replaces the default. When a posterior is too
#'   narrow for the default or for `points`, the number is increased
#'   (one variable: at most 63 on an adaptive and 241 on a fixed grid; 31 or 11 per
#'   dimension on a fixed grid with more dimensions, 61 for two dimensions with a kink);
#'   your own number is never changed.
#'   See the section on the quadrature check.
#' @param max_iter Maximum number of iterations, over all placements of an adaptive grid.
#' @param tol Stop when the objective changes by less than `tol`.
#' @param init Starting values: a named list with some or all variables, or a fit from
#'   [cond_ecm()], [cond_newton()] or [cond_gibbs()] of the same model and data. By default
#'   those of the model, improved by [cond_start()] when it applies. A model can have several
#'   local maxima, for example a DINA model with guessing above one minus slipping. With your
#'   own starting values, compare the log-likelihood with that of the default start.
#' @param accelerate Use SQUAREM.
#' @param adaptive Adaptive Gauss–Hermite quadrature: each person's grid is centred at
#'   the conditional mode with the curvature there, and the fit is rerun from the
#'   estimates until the parameters stop moving. `NULL` (default) turns it on for one
#'   normal variable with a known mean and standard deviation, for several integrated
#'   variables whose prior has estimated parameters, and for a `multi_normal()` variable
#'   with an estimated covariance. If the grid check then fails for one variable (ML
#'   slopes that go to infinity make the posteriors far from normal), the fixed grid is
#'   run too, and the fit with the smaller change is kept. It is not available for a
#'   likelihood with a kink in the integrated variable, like `asymmetric_laplace()` or
#'   `max()`, or with your own CM steps.
#'   `adaptive = FALSE` together with `collapse = TRUE` is the method of Bock and Aitkin (1981):
#'   the same nodes for everybody, and persons with the same data are merged.
#' @param max_phases Maximum number of adaptive phases. A phase cut short because the grid no longer covers
#'   the posteriors is not counted.
#' @param bounds Optional box constraints for the CM steps: a named list,
#'   `list(guess = c(-9.21, 9.21))`, in the scale of the variable. ML
#'   estimates on the boundary of the parameter space (a probability going to
#'   0, its logit to -Inf) make EM converge sublinearly; a bound stops such an
#'   element at the bound (GDINA keeps probabilities between `1e-4` and `1 - 1e-4`,
#'   that is logits in +-9.21) and lets the others converge. `fit$at_bounds`
#'   lists the elements that end on a bound. Starting values in
#'   `init` must lie inside; all others (from the data or from the model) are moved inside.
#'   Elements held by `fix()` keep their values, also outside the bounds.
#' @param newton When elements keep drifting toward the boundary (ML with a
#'   probability going to 0 or 1), take ECME-style steps on the observed-data
#'   objective itself: a Newton direction in the drifting elements, then a
#'   line search that doubles the step while the objective rises. EM only
#'   creeps along such a direction; the line search walks down the
#'   exponential tail in a few evaluations. Checked every 25 iterations.
#' @param cm_steps Newton steps per CM step for a block without a closed-form
#'   update (ordinal and nominal items, discriminations, cutpoints). One step
#'   that raises the expected complete-data objective is a generalized EM
#'   step and keeps EM monotone; iterating it to the CM optimum costs a full
#'   pass over the data per step and does not cut the number of EM
#'   iterations. The default 1 is 5 to 14 times faster on PCM, GPCM and GRM
#'   with the same optimum. Blocks that share their units (the slopes and
#'   intercepts of an item) take one joint Newton step.
#' @param collapse Compute the E-step and the objective once per group of
#'   persons with the same posterior node weights, weighted by its size. This
#'   needs one one-dimensional `quadrature()` variable and one unit per person;
#'   its prior may differ between persons (group means, a latent regression).
#'   When the slopes are known, or all items share one slope (Rasch, PCM), the
#'   total score is sufficient: persons with the same items, prior and total
#'   score form one class. Otherwise only persons with identical rows (same
#'   items, responses and covariates) are grouped, as mirt and TAM do. The fit
#'   is the same as without collapsing (up to rounding); `eap`, `psd` and the
#'   node weights are returned for every person. Models outside this scope,
#'   or with no two persons alike, run without collapsing.
#' @param saddle Check the point where ECM stops on the observed-data objective
#'   (the integral over the latent variables), with its gradient and curvature. A
#'   fixed point of ECM need not be a mode: from a symmetric start (the slopes
#'   of a nominal response model all at 0) every step keeps the symmetry, and ECM
#'   stops at a saddle point. When the objective rises along some direction,
#'   ECM runs again from a point on each side of it, and the better fit is
#'   kept (at most twice; `left_saddle` in the result counts it). When both
#'   sides give the same objective (mirror modes: all slopes and the latent
#'   variable change sign together) the fit with the larger parameter values is
#'   kept. When a Newton step promises a higher objective, or a standard deviation or a
#'   slope at 0 does better inside its range, ECM goes on from there. The
#'   check is skipped for the bifactor reduction and for a model that is too large for it.
#' @param analytic Find the integrated variable that is exactly normal given the other
#'   integrated variables and the data (speed given ability in a joint model of
#'   responses and response times). Its nodes are placed at that normal distribution, and
#'   3 of them give the exact integral. `FALSE` treats it like any other variable.
#' @section Vectors marked laplace():
#' `w ~ normal(0, curve_sd, dim = K) |> laplace()` says that the vector `w` is
#' integrated out before the other parameters are estimated. This is needed
#' for the weights of a smooth curve ([jaba.graph::smooth_basis()]): estimated
#' together with `curve_sd`, they pull it toward 0. The fit is the mode of all
#' other parameters after `w` is integrated out with the Laplace
#' approximation. The parameters themselves (items, level, slope) are not
#' integrated out.
#'
#' Each E-step finds the mode of `w` by Newton steps, with the
#' `quadrature()` variable summed out. The CM steps then use the covariance of
#' `w`: every normal density gets the expected square of what `w` adds to its
#' residual. When all rows are normal this is exact. For other rows the
#' Laplace approximation has a determinant that also depends on the other
#' parameters, directly and through the mode of `w`. The steps contain these
#' derivatives, so ECM stops at the maximum of the objective it prints. This
#' holds for logit and probit rows that read `w`, with or without a
#' `quadrature()` variable in the same rows, and for `w` in the mean of a
#' `quadrature()` variable, whatever rows read that variable. One step can
#' lower the objective by a very small amount in these models.
#'
#' After the last step the printed objective is tested by differences, which
#' do not use the formulas of the steps. When a Newton step can still raise
#' it, ECM goes on from the better point. When ECM cannot get there and the
#' gain is above 0.001, the fit has `converged = FALSE` and a warning that
#' names the elements. This can also come from a grid with too few nodes, and
#' the cure is then a larger `n_nodes`. `saddle = FALSE` leaves this test out:
#' with a large `tol` the fit can then stop below the maximum and still say
#' `converged = TRUE`.
#'
#' `w` must have a normal prior without bounds, and it must enter normal,
#' lognormal, logit or probit rows through a sum such as `wiggle %*% w`. The
#' curve can be in the mean of a response or in the mean of a `quadrature()`
#' variable. Several vectors can be marked. Other models stop, with the name
#' of [cond_gibbs()].
#'
#' An effect per person or per group can be marked too:
#' `u ~ normal(0, u_sd, dim = N) |> laplace()`, read as `u[person]`. This
#' is how a growth curve gets a person effect. The limit is 1000 elements,
#' but it gets slow long before that: a 2PL with 300 persons and 4 occasions
#' took 110 seconds, and [cond_gibbs()] 11 seconds.
#'
#' `coef()`, `vcov()` and `summary()` list `w` after the parameters, and its
#' covariance contains the uncertainty of the parameters.
#' [jaba.graph::smooth_curve()] gives the curve with its band. The band uses a
#' normal approximation at the mode, so it is a little narrower than the band
#' from [cond_gibbs()]. With `curve_sd ~ gamma(2, 2)` the SD stays above 0.
#' With a prior like `half_normal(1)` it can be exactly 0. The curve is then
#' a straight line and the band ignores any bend. When the objective stops
#' changing, the fit compares the SD with 0 and takes 0 when that is not lower.
#' A weak curve can have two maxima, one above 0 and one at 0. ECM also runs from
#' an SD of 0, and the higher of the two is kept (see `saddle`).
#' With few data per bend the band is too narrow; see [jaba.graph::smooth_basis()].
#'
#' @section Quadrature check:
#' On a fixed grid the nodes are `pi / sqrt(n_nodes + 1/2)` prior standard deviations apart. After the
#' fit this distance is divided by the smallest posterior standard deviation of a
#' person (`fit$grid_check$spacing`), and the objective is computed once more on a
#' finer grid (`fit$grid_check$change`; with a kink in two or more dimensions the change is
#' extrapolated to the whole error, which falls slowly there). You get a warning when the distance is above
#' 1.5 posterior standard deviations or the objective moves by more than 0.1. A change of
#' more than 1 means that the log-likelihood is wrong (a slope that goes to infinity), and
#' the fit reports `converged = FALSE`. Above
#' 2 there are no standard errors either. [cond_check_grid()] says how far a finer grid
#' would move every estimate. When the standard deviation of the
#' integrated variable itself becomes smaller than the distance between the nodes of
#' a fixed grid, the objective has no maximum, and the fit reports `converged = FALSE`.
#'
#' A likelihood that jumps in the integrated variable, like `step(theta - b)`, stops: the
#' error of the quadrature does not go away with more nodes. Use [cond_gibbs()]. The
#' integrated variable needs a normal prior without `lower` and `upper`.
#' @section Warnings:
#' The warnings have classes, for `withCallingHandlers()` or `tryCatch()`:
#' `jaba_not_converged` (the estimates are not a maximum, or `max_iter` was too small),
#' `jaba_boundary` (an estimate on a limit of its range, or one that has no finite
#' maximum) and `jaba_coarse_grid` (more nodes are needed).
#' @section Convergence:
#' `converged` is `TRUE` only when the objective stopped changing, no element of a
#' block with Newton steps can still raise it, and the check of `saddle = TRUE` finds nothing better:
#' no direction in which the objective curves upward, and less than 0.001 to gain from a Newton step.
#' The check does not depend on the unit of the data. Otherwise `converged` is `FALSE`, with a
#' warning that names the elements (`fit$not_stationary`). `TRUE` does not say that the highest
#' of several maxima was found. When an element on a bound
#' takes the slope away from another one (`b` in `a * (theta - b)` at `a = 0`), both
#' are moved together, and ECM goes on from the better point. A fit that reaches `max_iter`
#' has `converged = FALSE` and a warning. A row of data that reads
#' more than one person's value of an integrated variable (`theta[p1] - theta[p2]`)
#' cannot be integrated one person at a time: the function stops before the fit.
#' `fit$rows_used` shows that every row was used once.
#' @section Units:
#' A parameter without bounds is measured in its own unit, a power of 2 near its
#' typical size, which comes from the spread of the data and the expressions of the model. Steps, limits
#' and stopping rules use that unit, so a response or a covariate in other units (with
#' priors in the same units) takes nearly the same path. Parameters with bounds are
#' on the log or logit scale. `history` in the result is on these scales.
#' @section Graphs and rules:
#' `cm` can also be a graph from [jaba.code::cond_messages()] (with your changes to
#' messages and nodes) or rules from [jaba.code::cond_rules()] that do not draw. The
#' fit is then the program [jaba.code::cond_code()] writes, run in plain R: plain ECM
#' with the `quadrature()` variable summed out, or EM for the joint mode when
#' the model has none. Only `n_nodes`, `max_iter`, `tol` and `init` are used.
#' The result is the list the program returns, with `code` and `rules`.
#' An unchanged graph with the built-in rules is what this function does
#' already: it is run as `cond_ecm(cm, ...)`, with all settings.
#' @return A `jaba_cond_ecm` object (`coef()`, `vcov()`, `logLik()`,
#'   `nobs()`, `confint()` and `summary()` work on it; see [jaba-methods]):
#'   a list with `values`, `objective` (the trace, one entry per
#'   iteration; with adaptive nodes the trace on the last grid), `eap` and `psd` of the quadrature variable, `iterations`
#'   (SQUAREM cycles, or ECM iterations without acceleration), `n_steps` (ECM
#'   iterations run in all), `n_accepted` (accepted extrapolations),
#'   `converged`, `n_patterns` (the number of groups of persons when the fit
#'   was collapsed, otherwise `NULL`), `left_saddle` (see `saddle`), `n_nodes`,
#'   `grid_check`, `grid_gap` (the change of the objective on a finer grid), `algorithm`, `rows_used`, `not_stationary` (see the sections), and the
#'   settings.
#' @examples
#' # A Rasch model with an estimated SD of theta: 100 persons, 5 items
#' set.seed(1)
#' d <- list(person = rep(1:100, 5), item = rep(1:5, each = 100), N = 100, J = 5)
#' d$y <- rbinom(500, 1, plogis(rnorm(100)[d$person] - seq(-1, 1, length.out = 5)[d$item]))
#' m <- jaba.graph::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   sigma ~ half_normal(2)
#'   theta ~ normal(0, sigma, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(m, d)
#' fit <- cond_ecm(cm, prior = "ml")
#' fit
#' coef(fit)
#' logLik(fit)
#' @export
cond_ecm <- function(cm, plan = cond_plan(cm), prior = c("map", "ml"), n_nodes = NULL,
                     max_iter = 1000, tol = 1e-8, init = cm$values, accelerate = TRUE,
                     adaptive = NULL, max_phases = 6, bounds = NULL, newton = TRUE, cm_steps = 1,
                     collapse = TRUE, saddle = TRUE, analytic = TRUE) {
  if (inherits(cm, c("jaba_cond_messages", "jaba_cond_rules"))) {
    if (!requireNamespace("jaba.code", quietly = TRUE)) {
      stop("jaba: install 'jaba.code' to run message graphs or rules", call. = FALSE)
    }
    # 沒改過的圖配內建的規則：交給引擎（所有設定都適用）
    g <- jaba.code::code_graph_engine(cm, "ecm")
    if (is.null(g)) {
      return(jaba.code::code_graph_fit(cm, "ecm", n_iter = if (missing(max_iter)) NULL else max_iter, tol = tol, n_nodes = n_nodes,
        init = if (missing(init)) list() else init))
    }
    if (missing(plan)) plan <- g$plan
    cm <- g$cm
  }
  check_engine(cm, "ecm")
  check_plan(plan, "cond_ecm()")
  prior <- match.arg(prior)
  say_held(cm)
  fit_from <- function(init, like = NULL) ecm_fit(cm, plan, prior, n_nodes, max_iter, tol, init, accelerate, adaptive, max_phases,
    bounds, newton, cm_steps, collapse, report = FALSE, analytic = analytic, like = like)
  fit <- fit_from(if (missing(init)) NULL else init)
  if (isTRUE(saddle)) fit <- ecm_leave_saddle(cm, fit, fit_from)
  ecm_report(fit)
  fit
}

# cond_ecm() 與 cond_fit() 共用。init 是 NULL 時用 cond_start() 的起始值。
# custom：使用者的 CM 步（R/fit.R），callbacks：回呼。有使用者的步驟時不合併相同的人、也不先跑放開位置的模型，
# 因為使用者的步驟是照原來的資料寫的。report = FALSE：檢查的結果留在 fit 裡，由呼叫端決定要不要警告
ecm_fit <- function(cm, plan, prior, n_nodes, max_iter, tol, init, accelerate, adaptive, max_phases, bounds, newton,
                    cm_steps, collapse, custom = list(), callbacks = list(), report = TRUE, analytic = TRUE, algorithm = "ecm", like = NULL,
                    signs = is.null(init)) {
  force(signs)
  rivals <- NULL
  hooked <- length(custom) > 0 || !is.null(attr(custom, "order")) || length(callbacks) > 0
  if (length(attr(plan, "cut")) > 0) {
    stop("jaba: a plan with `cut` has no objective function to maximize; use cond_gibbs(cm, plan)", call. = FALSE)
  }
  if (!is.null(cm$cml)) {
    if (hooked) stop("jaba: steps and callbacks are not available for conditional ML (cml = )", call. = FALSE)
    return(cml_mode(cm, plan, prior, fit_values(cm, init) %||% cm$values, max_iter))
  }
  marked <- length(cm$latent$laplace) > 0
  if (marked) laplace_options(cm, bounds, custom)
  if (length(custom) > 0 || marked) collapse <- FALSE
  plan <- elem_boxes(cm, plan)
  own_start <- !is.null(init)
  # 使用者自己給的起始值在 bounds 外面時停下來說；其他的（模型的預設值、從資料算的）移到裡面
  given <- c(names(cm$source$inits), if (own_start && !identical(init, cm$values)) names(init))
  if (!own_start && !is.null(bounds)) apply_bounds(plan, bounds, move_inside(cm, plan, bounds[setdiff(names(bounds), given)], cm$values))
  if (is.null(init)) {
    init <- cond_start(cm, plan, collapse)
  } else if (identical(init, cm$values)) {
    init <- enforce_fixed(cm, init)
  } else {
    init <- grid_init(cm, init)
  }
  # 從前一次停下來的地方繼續時，停在 0 的標準差留在 0，不必再從正的值縮一次
  if (marked && is.null(like)) init <- laplace_start(cm, plan, init)
  # ML：先在放開位置限制的等價模型上收斂，再回到原來的模型收尾（見 location_relax()）
  px <- if (prior == "ml" && is.null(bounds) && accelerate && length(custom) == 0 && !marked) location_relax(cm, plan)
  if (!is.null(px)) {
    first <- ecm_fit(px$cm, px$plan, "ml", n_nodes, max_iter, tol, init, accelerate, adaptive, max_phases, NULL, newton,
      cm_steps, collapse, report = FALSE, analytic = analytic, algorithm = algorithm, like = like, signs = signs)
    init <- px$back(first$values)
    rivals <- lapply(first$rival_starts, px$back)
    signs <- FALSE
  }
  plan <- ald_blocks_numeric(plan, cm)
  # 從前一次擬合繼續時停在界上的值可以留在界上
  if (!is.null(bounds)) {
    init <- move_inside(cm, plan, if (own_start && is.null(like)) bounds[setdiff(names(bounds), given)] else bounds, init, edge = !is.null(like))
  }
  plan <- apply_bounds(plan, bounds, init, edge = !is.null(like))
  # like：從另一次擬合停下來的地方繼續，格點也沿用它的（種類與節點數），不從預設的節點數再加密一次
  if (!is.null(like)) adaptive <- like$adaptive
  asked <- adaptive
  # 先驗是常數的一維常態：格點預設也跟著每個人走（節點少、又比較準）。使用者的步驟讀的是所有人共用的節點
  adaptive <- adaptive %||% default_adaptive(cm, plan, n_nodes, custom)
  auto <- is.null(asked) && isTRUE(adaptive) && !hooked
  asked <- adaptive
  # 先驗依參數而定時，所有人共用的格點放在 base 的先驗上，一開始是起始值
  base <- init
  grid_at <- \(n) {
    at <- cm
    at$values[cm$est_vars] <- base[cm$est_vars]
    s <- keep_seed(ecm_setup(at, plan, prior, n, asked, analytic))
    s$grid_base <- base[cm$est_vars]
    s
  }
  setup <- grid_at(n_nodes)
  if (is.numeric(like$n_nodes) && is.numeric(setup$n_nodes) && !identical(like$n_nodes, setup$n_nodes)) {
    finer <- tryCatch(grid_at(like$n_nodes), error = function(e) NULL)
    if (!is.null(finer)) setup <- swap_grid(setup, finer)
  }
  setup$algorithm <- algorithm
  setup$unit <- param_units(cm, plan, init)
  setup$param_size <- param_sizes(cm)$size[setup$params]
  if (isTRUE(adaptive) && isTRUE(setup$kinks)) {
    v <- setdiff(setup$latent, cm$latent$sum)
    stop("jaba: adaptive = TRUE needs a smooth likelihood, and ",
      paste0(utils::head(kink_names(cm, setup$weighted_decls, v), 3), "()", collapse = " and "), " has kinks. Leave `adaptive` out ",
      "(the fit then uses a dense fixed grid), or use cond_gibbs()", call. = FALSE)
  }
  adaptive <- adaptive %||% (isTRUE(setup$prior_varies) && !is.null(setup$grid_z) && length(setup$disc_cols) == 0 &&
    !isTRUE(setup$kinks))
  if (adaptive && length(setup$disc_cols) > 0) {
    stop("jaba: adaptive quadrature is not available when a discrete variable is enumerated with it", call. = FALSE)
  }
  if (adaptive && !is.null(setup$bifactor)) {
    stop("jaba: adaptive quadrature is not available for the bifactor reduction (it needs one grid shared by a person's groups)",
      call. = FALSE)
  }
  adapt <- if (isTRUE(setup$joint) || isFALSE(setup$latent_block$conjugate)) adapt_setup_numeric else adapt_setup
  if (adaptive && is.null(setup$grid_z)) {
    stop("jaba: adaptive quadrature is available for a multi_normal() |> quadrature() variable", call. = FALSE)
  }
  if (adaptive && length(custom) > 0) {
    stop("jaba: your own CM steps need a fixed grid; adaptive quadrature moves it for every person", call. = FALSE)
  }
  ctx <- if (hooked) new_ctx(cm, plan, "ecm", callbacks)
  setup$custom <- custom
  setup$ctx <- ctx
  # 相同情況的合併（R/collapse.R）：不在範圍內時是 NULL，照原本的路徑跑
  setup$adaptive <- adaptive
  col <- if (isTRUE(collapse)) keep_seed(collapse_setup(cm, plan, setup)) else NULL
  if (!is.null(col)) col$setup$ctx <- ctx
  run <- col %||% list(cm = cm, plan = plan, setup = setup)
  if (signs && max_iter > 1) init <- start_signs(run$cm, run$plan, run$setup, init, skip = c(names(cm$source$inits), names(bounds)))
  # 目標函數差不多高的其他正負號：跑完之後由 ecm_leave_saddle() 也各跑一次
  rivals <- attr(init, "rivals") %||% rivals
  attr(init, "rivals") <- NULL
  from <- first_init <- init
  grown <- list()
  n_place <- 0
  # 前一次擬合停在 0 旁邊的標準差（laplace_shrink()），起始值沒有把它放大的話繼續留在那裡
  near_zero <- like$near_zero
  near_zero <- near_zero[vapply(names(near_zero), \(v) isTRUE(all(init[[v]][near_zero[[v]]] < 1.5 * like$values[[v]][near_zero[[v]]])), logical(1))]
  repeat {
    fit <- ecm_phases(run$cm, run$plan, run$setup, from, adapt, max_phases, max_iter, tol, accelerate, newton, cm_steps, near_zero = near_zero)
    near_zero <- fit$near_zero
    if (max_iter < 2 || length(fit$unbounded) > 0) break
    # 固定的格點放錯地方：先驗的標準差和放格點時差很多。換到估計值的位置再跑
    place <- if (!isTRUE(adaptive) && !hooked && n_place < 6) grid_replace(cm, plan, run$setup, fit$values, base, first_init)
    if (!is.null(place)) {
      n_place <- n_place + 1
      base <- place$base
      grid <- grid_at(run$setup$n_nodes)
      run$setup <- swap_grid(run$setup, grid)
      if (is.null(col)) setup <- run$setup else setup <- swap_grid(setup, grid)
      from <- place$from
      next
    }
    # 節點夠不夠密（R/ecm.R 的 grid_check()）。使用者沒有指定節點數時加密再跑，從目前的估計值出發，很快
    chk <- grid_check(run, fit, adapt, grid_at)
    # 適應式是預設選的、卻不夠準時（作答幾乎是階梯函數，事後不像常態），固定的格點也跑一次，留下加密後變化比較小的那個
    if (auto && (!isTRUE(abs(chk$change) <= 0.1) || any(diff(fit$phases$objective[!fit$phases$stale]) < -0.1))) {
      auto <- FALSE
      fixed <- tryCatch(ecm_fit(cm, plan, prior, n_nodes, max_iter, tol, first_init, accelerate, FALSE, max_phases, NULL, newton,
        cm_steps, collapse, report = FALSE, analytic = analytic, algorithm = algorithm), error = function(e) NULL)
      # 兩邊都差超過 1（斜率跑到無窮大）：變化的大小看停在哪裡，差不到一倍就用固定的，標準誤才看得出沒有極大點
      slack <- if (isTRUE(abs(chk$change) > 1)) 2 else 1
      if (isTRUE(abs(fixed$grid_check$change) < slack * abs(chk$change)) || (!is.null(fixed) && !is.finite(chk$change %||% NA))) {
        # 適應式剛試過、比較差，警告裡不要再建議它
        if (!is.null(fixed$grid_check)) fixed$grid_check$can_adapt <- FALSE
        fixed$rival_starts <- rivals
        if (report) ecm_report(fixed)
        return(fixed)
      }
    }
    more <- if (!hooked && sum(fit$iterations) < max_iter) grid_more(run$setup, chk)
    finer <- if (!is.null(more)) tryCatch(grid_at(more), error = function(e) NULL)
    if (is.null(finer)) {
      fit$grid_check <- chk
      break
    }
    from <- fit$values
    # 換上新格點之前，先在目前的值上看它夠不夠密；不夠就直接再加密，中間的格點不必跑完
    while (!is.null(finer)) {
      grown <- c(grown, list(run$setup$n_nodes))
      run$setup <- swap_grid(run$setup, finer)
      if (is.null(col)) setup <- run$setup else setup <- swap_grid(setup, finer)
      more <- if (grid_can_grow(run$setup)) grid_more(run$setup, grid_check(run, grid_state(run, from, adapt), adapt, grid_at))
      finer <- if (!is.null(more)) tryCatch(grid_at(more), error = function(e) NULL)
    }
  }
  if (length(grown) > 0) fit$grid_check$tried <- grown
  fit$n_nodes <- run$setup$n_nodes
  if (is.null(col)) setup <- fit$setup
  fit$adaptive <- adaptive
  if (!is.null(px)) fit$expanded <- list(phases = first$phases, n_steps = sum(first$phases$n_steps))
  if (!is.null(col)) {
    # 壓縮過的模型留在 fit$collapse（cond_se()、cond_check_ecm() 用它算目標函數）；
    # fit$cm、fit$plan、fit$setup 換回完整的，cond_scores() 這類以人為單位的函數照常用
    fit$collapse <- list(cm = fit$cm, plan = fit$plan, setup = fit$setup)
    fit$n_patterns <- col$setup$n_units
    setup <- expand_setup(setup, fit$setup)
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- init
    fit$cm <- cm
    fit$plan <- plan
    fit$setup <- setup
  }
  if (hooked) {
    ctx$fit <- fit
    ctx_hook(ctx, "on_fit_end")
    fit$records <- ctx_records(ctx)
    fit$stopped <- isTRUE(ctx$stop)
    # 環境不留在結果裡（裡面有整個模型）
    fit$setup$ctx <- NULL
    if (!is.null(fit$collapse)) fit$collapse$setup$ctx <- NULL
  }
  fit$rival_starts <- rivals
  fit$zero_sd <- zero_sd_vectors(cm, plan, setup, fit$values)
  fit$grid_gap <- fit$grid_check$change
  if (length(fit$not_stationary) > 0 || length(fit$unbounded) > 0 || length(fit$zero_sd$zero) > 0 || isTRUE(fit$grid_check$collapsed) || !is.finite(utils::tail(fit$objective, 1))) fit$converged <- FALSE
  # 迭代次數用完了（使用者的回呼叫停的不算）
  fit$out_of_steps <- !isTRUE(fit$converged) && max_iter > 1 && !isTRUE(ctx$stop)
  # 加密之後差超過 1：斜率跑到無窮大時作答函數變成兩個節點之間的一階，對數概似是錯的
  fit$bad_grid <- max_iter > 1 && !isTRUE(fit$grid_check$collapsed) && isTRUE(abs(fit$grid_gap %||% 0) > 1)
  if (fit$bad_grid) fit$converged <- FALSE
  fit$used_all <- sum(fit$iterations) >= max_iter
  if (report) ecm_report(fit)
  fit
}

# 有類別的警告，程式可以用 withCallingHandlers() 只接其中一種
warn_as <- function(class, ...) {
  warning(structure(class = c(class, "warning", "condition"), list(message = paste0("jaba: ", ...), call = NULL)))
}

# 跑完之後要告訴使用者的事：停的地方不是極大點、停在範圍的邊上、節點太疏、目標函數沒有上界
ecm_report <- function(fit) {
  some <- \(x) paste(c(utils::head(x, 5), if (length(x) > 5) "..."), collapse = ", ")
  what <- if (identical(fit$algorithm %||% "ecm", "ecm")) "ECM" else "The maximization"
  chk <- fit$grid_check
  bad <- function(...) {
    warn_as("jaba_not_converged", ...)
    told <<- TRUE
  }
  told <- isTRUE(chk$collapsed) || isTRUE(fit$bad_grid)
  map <- identical(fit$prior, "map")
  if (!is.finite(utils::tail(fit$objective, 1))) {
    bad("the objective is not a finite number at the last values, so the estimates cannot be used (converged = FALSE). ",
      "Try other starting values with `init`")
  }
  no_top <- length(fit$unbounded) > 0 || length(fit$zero_sd$zero) > 0
  # laplace() 的 CM 步在太疏的格點上不準，先加節點。停下來的點用檢查的門檻（ecm_leave_saddle() 的 0.001）比，
  # 步數用完時和下面說格點太疏的警告用同樣的門檻：少跑幾步的人要的是步數
  coarse <- \(gap) !is.null(fit$setup$laplace) && (isTRUE(any(chk$spacing > 1.5)) || isTRUE(abs(chk$change %||% 0) > gap))
  more_nodes <- paste0("The grid is too coarse for these steps: use more `n_nodes`", if (isTRUE(chk$can_adapt)) " or adaptive = TRUE")
  if (length(fit$not_stationary) > 0 && !no_top) {
    bad(what, " stopped where the objective can still go up, so this is not a maximum (converged = FALSE). ",
      "Elements with a slope left: ", some(fit$not_stationary), ". ", if (is.null(fit$setup$laplace)) {
        "Try other starting values with `init`"
      } else if (is.null(chk)) {
        "Try other starting values with `init` or a smaller `tol`, or use cond_gibbs()"
      } else if (coarse(1e-3)) {
        paste0(more_nodes, ", or cond_gibbs()")
      } else {
        "Try other starting values with `init`, a smaller `tol` or more `n_nodes`, or use cond_gibbs()"
      })
  }
  if (length(fit$unbounded) > 0) {
    bad("the standard deviation (scale) of ", some(fit$unbounded), " goes to 0. The objective has no upper limit there, so this is ",
      "not a maximum (converged = FALSE). ", scale_advice(fit))
  }
  report_zero_sd(fit)
  # 值已經沒有意義，格點與範圍的警告不用再說
  if (no_top) return(invisible())
  if (isTRUE(fit$out_of_steps) && !told && !isTRUE(fit$identical_classes)) {
    moving <- union(fit$drifting, union(fit$toward_boundary, still_moving(fit)))
    text <- paste(c(what, sprintf(" has not converged after %d iterations (converged = FALSE); the last one changed the objective by %.2g. ",
      as.integer(fit$iterations), if (length(fit$objective) > 1) diff(utils::tail(fit$objective, 2)) else NA_real_),
      if (length(moving) > 0) c("Still moving: ", some(moving), ". ")), collapse = "")
    if (length(fit$drifting) > 0) {
      warn_as(c("jaba_boundary", "jaba_not_converged"), text, some(fit$drifting), " keeps moving in one direction, so the maximum is ",
        "probably on the limit of its range. ", if (map) paste0(tighter(fit, fit$drifting), ", or use `bounds`") else "Use prior = \"map\", or `bounds`")
    } else {
      bad(text, "The estimates can be far from the maximum. ", if (coarse(0.1)) {
        paste0(more_nodes, if (!isFALSE(fit$used_all)) ", and then a larger `max_iter`")
      } else {
        paste0("Use ", if (!isFALSE(fit$used_all)) "a larger `max_iter`, or ", "other starting values with `init`", if (!map) ", or prior = \"map\"")
      })
    }
  }
  # 曲線的標準差是 0：report_zero_sd() 已經說過
  at_limits <- fit$at_limits[!coordinate_vars(fit$at_limits) %in% fit$zero_sd$flat]
  if (length(at_limits) > 0) {
    warn_as("jaba_boundary", "on the limit of the range: ", some(at_limits),
      ". There is no standard error for these elements", if (identical(fit$prior, "ml")) ". prior = \"map\" with a weak prior keeps them inside")
  }
  # 停在使用者給的 bounds 上的元素就是要停在那裡
  away <- setdiff(union(fit$running_away, fit$running_together), c(fit$at_limits, fit$drifting, fit$at_bounds))
  away <- away[!coordinate_vars(away) %in% fit$zero_sd$flat]
  zero <- intersect(away, fit$at_zero)
  if (length(zero) > 0) {
    warn_as("jaba_boundary", "the objective is highest when ", some(zero), if (length(zero) > 1) " are 0, the limit of their range" else " is 0, the limit of its range",
      ". The value printed depends on `tol`, and there is no standard error. Leave the term out, or use ",
      if (map) "a prior that is 0 at 0" else "prior = \"map\" with a prior that is 0 at 0")
  }
  away <- setdiff(away, zero)
  if (length(away) > 0) {
    warn_as("jaba_boundary", "there is no maximum inside the range for ", some(away), ": the objective goes up, more and more ",
      "slowly, as the value moves to its limit or to infinity. The value depends on `tol`, and its standard error means nothing. ",
      if (map) tighter(fit, away) else "Use prior = \"map\"")
  }
  if (!is.null(fit$steep_unchecked)) {
    message("jaba: the slopes were not checked for a missing maximum: ", fit$steep_unchecked)
  }
  if (length(fit$singular_cov) > 0) {
    v <- unique(sub("^chol\\((.*)\\)\\[.*$", "\\1", fit$singular_cov))
    warn_as("jaba_boundary", "the covariance matrix ", some(v), " is singular at the estimate: a variance is 0, or a correlation is 1 or -1. ",
      "The data do not show that all the variables in it are needed. ",
      if (map) "Use a simpler model, or a prior that keeps the matrix inside its range" else "Use a simpler model, or prior = \"map\"")
  }
  if (length(fit$no_effect) > 0) {
    warn_as("jaba_no_effect", some(fit$no_effect), if (length(fit$no_effect) > 1) " have" else " has", " no effect on the likelihood at the ",
      "last value: a function such as pmax() or ifelse() is flat there. Another starting value can give a higher maximum: use `init`")
  }
  if (is.null(chk)) return(invisible())
  asked <- model_points(fit$cm, names(chk$n_nodes)[!fit$setup$n_nodes_user])
  more <- names(asked)[chk$n_nodes[names(asked)] > asked]
  if (length(more) > 0) {
    message(sprintf("jaba: quadrature(points = %d) is too few for `%s` on this grid; %d nodes were used. `n_nodes` sets a number that is not changed",
      as.integer(asked[[more[1]]]), more[1], chk$n_nodes[[more[1]]]))
  }
  if (isTRUE(chk$collapsed)) {
    warn_as(c("jaba_coarse_grid", "jaba_not_converged"), "the prior sd of `", chk$small, "` became smaller than the distance between the nodes. On a fixed grid the ",
      "objective then grows without a limit, so the estimates are wrong (converged = FALSE). ",
      if (chk$can_adapt) "Use adaptive = TRUE" else "Give the scale a prior, or use cond_gibbs()")
    return(invisible())
  }
  say <- \(...) warn_as("jaba_coarse_grid", ...)
  # 分位數模型：格點上的目標函數是鋸齒狀的，ECM 停在哪個齒上看起始值，加密也還是鋸齒
  no_grid <- if (data_kinks(fit)) paste(", or cond_gibbs(), which needs no grid for", ald_name(fit)) else ""
  wide <- chk$spacing[is.finite(chk$spacing) & chk$spacing > 1.5 | is.infinite(chk$spacing)]
  if (length(wide) > 0) {
    v <- names(wide)[which.max(wide)]
    say(sprintf("the nodes of `%s` are too far apart: the distance is %.1f posterior sds for %s[%d] (%d nodes). ",
      v, max(wide), v, chk$unit[[v]], chk$n_nodes[[v]]), if (max(wide) > 2) "Standard errors are not computed. ",
      sprintf("Use more nodes, for example n_nodes = c(%s = %d)%s%s", v, chk$need[[v]], if (chk$can_adapt) " or adaptive = TRUE" else "", no_grid))
  }
  if (isTRUE(fit$bad_grid)) {
    steep <- steep_elements(fit)
    warn_as(c("jaba_coarse_grid", "jaba_not_converged"), sprintf(paste0("the objective moves by %.2g on a finer grid (%s instead of %s nodes), ",
      "so the log-likelihood and the estimates are wrong (converged = FALSE). "), chk$change, paste(chk$finer, collapse = " x "),
      paste(chk$n_nodes, collapse = " x ")), if (length(steep) > 0) {
        sprintf("%s goes to infinity, and the response function becomes a step between two nodes. %sbounds = list(%s = c(0, 20))", some(steep),
          if (map) paste0(tighter(fit, steep), ", or use ") else "Use prior = \"map\", or ", coordinate_vars(steep[1]))
      } else if (map) paste0("Use more `n_nodes`", no_grid) else paste0("Use more `n_nodes`, or prior = \"map\"", no_grid))
  } else if (isTRUE(abs(chk$change) > 0.1)) {
    say(sprintf("the objective moves by %.2g on a finer grid (%s instead of %s nodes), so the grid is too coarse. ",
      chk$change, paste(chk$finer, collapse = " x "), paste(chk$n_nodes, collapse = " x ")), "Use more `n_nodes`", no_grid)
  }
  invisible()
}

# 標準差縮到 0 時要換的先驗。rt_model() 的模型寫出 rt_priors() 的引數
scale_advice <- function(fit) {
  cm <- fit$cm
  ml <- if (identical(fit$prior, "ml")) " and prior = \"map\"" else ""
  if (!is.null(attr(cm$source$model, "rt_model"))) {
    arg <- unique(ifelse(fit$unbounded == "zeta", "speed", "sigma"))
    return(sprintf("Use a prior that is 0 at 0, priors = rt_priors(%s) in rt_model()%s, or use cond_gibbs()",
      paste(sprintf("%s = c(shape = 2, scale = 0.1)", arg), collapse = ", "), ml))
  }
  width <- unique(unlist(lapply(cm$ir$decls, \(d) if (identical(d$type, "stoch") && d$target %in% fit$unbounded) {
    a <- jaba.graph::ir_dist_args(d)
    intersect(unlist(lapply(a[-1], all.vars)), fit$setup$params)
  })))
  sprintf("Give %s a prior that is 0 at 0, for example %s ~ inv_gamma(2, 1)%s, or use cond_gibbs()",
    if (length(width) > 0) paste0("`", width, "`", collapse = " and ") else "the standard deviations",
    if (length(width) > 0) width[1] else "variance", if (nzchar(ml)) paste0(",", sub("^ and", " and use", ml)) else "")
}

# 已經是 MAP 時的建議：哪個參數的先驗要窄一點
tighter <- function(fit, who) {
  v <- coordinate_vars(who)[1]
  if (!is.null(attr(fit$cm$source$model, "rt_model"))) {
    arg <- if (v %in% c("sigma", "sigma2")) "sigma" else if (v == "v") "speed" else if (v == "cc" || startsWith(v, "beta_")) "beta" else v
    now <- c(a = "c(1, 0.5)", b = "c(0, 1.5)", lambda = "c(0, 5)", rho = "0.5", beta = "0.5", sigma = "c(shape = 2, scale = 0.1)",
      speed = "c(shape = 2, scale = 0.1)")
    if (arg %in% names(now)) return(sprintf("Use a tighter prior, for example rt_priors(%s = %s)", arg, now[[arg]]))
  }
  sprintf("Give `%s` a tighter prior", v)
}

# 比同一個變數的其他元素大很多的正參數（斜率跑到無窮大）
steep_elements <- function(fit) {
  as.character(unlist(lapply(fit$plan[fit$setup$params], \(b) {
    x <- as.numeric(fit$values[[b$var]])
    if (!identical(as.numeric(b$support), c(0, Inf))) return(NULL)
    elem_names(b$var, length(x), fit$cm)[which(x > 50 * max(1, stats::median(x)))]
  })))
}

# ---- 節點數與格點的檢查 -------------------------------------------------------------

# 固定格點的預設節點數。一維 61：間距 pi / sqrt(Q + 1/2) 是先驗標準差的 0.4 倍，事後標準差大於 0.27 就夠密。
# 有折點的概似（ALD、min(t1 - b1, t2 - b2)）收斂慢，要更多。適應式格點照每個人的事後分配放，21 就夠
default_nodes <- function(D, moves = FALSE, kinks = FALSE) {
  if (D <= 1) return(if (kinks) 121L else if (moves) 15L else 61L)
  if (kinks) return(c(21L, 9L)[min(D, 3) - 1])
  c(9L, 5L)[min(D, 3) - 1]
}

# 自動加密的上限（每個維度）
most_nodes <- function(D, kinks = FALSE) c(241L, if (kinks) 61L else 31L, 11L)[min(max(D, 1), 3)]

# 每個積分變數的節點數。n_nodes 是 NULL（用 default）、一個數，或有名字的向量 c(theta = 21, zeta = 3)，
# 沒有寫到的變數用 default。default 是有名字的向量，model 是模型裡 quadrature(points = ) 寫的數（太疏時照樣加密）
node_counts <- function(n_nodes, default, model = NULL) {
  base <- default
  default[names(model)] <- as.integer(model)
  out <- default
  user <- rep(FALSE, length(out))
  if (!is.null(n_nodes)) {
    if (!is.numeric(n_nodes) || length(n_nodes) == 0 || any(!is.finite(n_nodes)) || any(n_nodes < 2 | n_nodes != round(n_nodes))) {
      stop("jaba: `n_nodes` must be a whole number of at least 2, or one per variable, like c(",
        paste(sprintf("%s = %d", names(default), default), collapse = ", "), ")", call. = FALSE)
    }
    if (is.null(names(n_nodes))) {
      if (length(n_nodes) > 1) {
        stop(sprintf("jaba: `n_nodes` has %d numbers without names. Write which variable each one is for, like c(%s)",
          length(n_nodes), paste(sprintf("%s = %d", names(default), default), collapse = ", ")), call. = FALSE)
      }
      out[] <- as.integer(n_nodes)
      user[] <- TRUE
    } else {
      out[names(n_nodes)] <- as.integer(n_nodes)
      user <- names(out) %in% names(n_nodes)
    }
  }
  list(n = out, user = user, base = base)
}

check_node_names <- function(n_nodes, latent) {
  if (is.null(names(n_nodes))) return(invisible())
  bad <- setdiff(names(n_nodes), latent)
  if (length(bad) == 0 && !anyDuplicated(names(n_nodes))) return(invisible())
  stop(sprintf("jaba: `n_nodes` names %s. %s", if (length(bad) > 0) paste0("`", bad[1], "`") else "a variable twice",
    if (length(latent) == 0) "This model has no quadrature() variable" else
      sprintf("The quadrature() variables are %s", paste0("`", latent, "`", collapse = ", "))), call. = FALSE)
}

# 一個區塊讀到的宣告在積分變數上有沒有折點（R/symbolic.R）
has_kinks <- function(cm, decls, latent) length(kink_names(cm, decls, latent)) > 0

# ALD 的密度在參數上也有折點，不管有沒有積分變數
reads_ald <- function(cm, decls) any(vapply(decls, \(k) identical(cm$families[[k]]$type, "ald"), logical(1)))

# 格點夠不夠密。節點在標準化的 z 上，間距是 pi / sqrt(Q + 1/2)。每個人的事後分配也在 z 上算標準差（好幾維時是
# 給定其他維度的條件標準差），間距除以它就是「間距是幾個事後標準差」：1.5 以內積分準，2 以上標準誤不可信。
# 再用密一倍的格點在同樣的參數值算一次目標函數，看差多少。run 是實際在跑的模型（合併過的或原來的）
grid_check <- function(run, fit, adapt, grid_at) {
  setup <- fit$setup
  n_nodes <- setup$n_nodes
  Z <- setup$grid_z %||% setup$z_nodes
  if (is.null(n_nodes) || is.null(Z) || is.null(fit$weights)) return(NULL)
  parts <- Filter(\(p) !p$discrete, setup$parts %||% list(list(var = setup$latent, cols = 1, discrete = FALSE)))
  W <- fit$weights
  if (!is.null(setup$pattern)) W <- W[setup$rep, , drop = FALSE]
  sds <- grid_posterior_sd(Z, W, setup$cont_cols, setup$disc_cols)
  spacing <- unit <- need <- list()
  for (p in parts) {
    s <- sds[, match(p$cols, setup$cont_cols), drop = FALSE]
    low <- which(s == min(s), arr.ind = TRUE)[1, ]
    spacing[[p$var]] <- pi / sqrt(n_nodes[[p$var]] + 0.5) / min(s)
    # 給定其他變數後正好是常態、格點又跟著每個人走的：3 個節點就是精確的積分
    if (isTRUE(setup$adaptive) && p$var %in% setup$exact_vars) spacing[[p$var]] <- 0
    # 合併過的列是類，回報那一類的代表人
    unit[[p$var]] <- as.integer(unname(if (!is.null(setup$rep)) setup$rep[low[[1]]] else
      if (is.null(p$unit_elems)) low[[1]] else p$unit_elems[low[[1]], low[[2]]]))
    # 格點很疏時標準差本身也算不準（事後機率擠在一個節點上），一次最多加密一倍
    need[[p$var]] <- as.integer(min(2 * ceiling((pi / (1.4 * min(s)))^2 / 2) + 1, 2 * n_nodes[[p$var]] + 1))
  }
  spacing <- unlist(spacing)
  collapsed <- if (!isTRUE(setup$adaptive)) grid_collapsed(run$cm, setup, fit$values)
  D <- length(setup$cont_cols)
  # n_nodes 是有名字的向量，finer 也是
  finer <- finer_nodes(n_nodes, D)
  value_with <- function(n) {
    tryCatch({
      s <- swap_grid(run$setup, grid_at(n))
      if (isTRUE(setup$adaptive)) s <- adapt(run$cm, s, fit$values)
      s$stack_cache <- new.env(parent = emptyenv())
      s$stack_init <- fit$values
      ecm_objective(run$cm, s, fit$values)$value
    }, error = function(e) NA_real_)
  }
  change <- NA_real_
  if (is.null(collapsed)) {
    now <- utils::tail(fit$objective, 1)
    change <- value_with(finer) - now
    # 斜率極大的題目，概似在兩個節點之間跳一階：節點加密一倍可能碰巧不變。多一個節點時位置錯開半格，再比一次
    if (D == 1 && !isTRUE(setup$adaptive)) {
      again <- value_with(finer + 1L) - now
      if (isTRUE(abs(again) > abs(change))) {
        change <- again
        finer <- finer + 1L
      }
    }
  }
  # 有折點時誤差大約和節點數成反比，換到 finer 只去掉一部分：換算成整個誤差
  if (isTRUE(setup$kinks) && D > 1) change <- change * max(finer / (finer - n_nodes))
  list(n_nodes = n_nodes, spacing = spacing, unit = unlist(unit), need = unlist(need), finer = finer,
    change = change,
    collapsed = !is.null(collapsed), small = collapsed, can_adapt = !isTRUE(setup$adaptive) && !isTRUE(setup$kinks) &&
      length(setup$disc_cols) == 0 && is.null(setup$bifactor) && (isTRUE(setup$joint) || isTRUE(setup$can_move) || D > 1))
}

finer_nodes <- function(n, D) if (D == 1) 2L * n + 1L else n + 2L * as.integer(ceiling(n / 4))

# 給 grid_check() 用：在 values 上算一次目標函數與權重，不跑 ECM
grid_state <- function(run, values, adapt) {
  s <- run$setup
  if (isTRUE(s$adaptive)) s <- adapt(run$cm, s, values)
  s$stack_cache <- new.env(parent = emptyenv())
  s$stack_init <- values
  at <- ecm_objective(run$cm, s, values)
  w <- if (is.null(s$freq)) at$weights else at$weights / s$freq
  # 和 ecm_run() 的結果一樣，展開回每個人
  if (!is.null(s$pattern)) w <- w[s$pattern, , drop = FALSE]
  list(setup = s, values = values, objective = at$value, weights = w)
}

# 每個單位在 z 上的（條件）事後標準差：單位 × 連續維度。有列舉的離散變數時分開看每個類別，取事後機率夠大的類別裡最小的
grid_posterior_sd <- function(Z, W, cont, disc) {
  n <- nrow(W)
  D <- length(cont)
  one <- function(cols) {
    w <- W[, cols, drop = FALSE]
    size <- rowSums(w)
    w <- w / size
    X <- Z[cols, cont, drop = FALSE]
    m <- w %*% X
    out <- matrix(Inf, n, D)
    if (D == 1) {
      out[, 1] <- sqrt(pmax(w %*% X^2 - m^2, 0))
    } else {
      # 共變數的反矩陣的對角：給定其他維度的條件精確度
      C <- array(0, c(n, D, D))
      for (i in seq_len(D)) for (j in seq_len(i)) C[, i, j] <- C[, j, i] <- drop(w %*% (X[, i] * X[, j])) - m[, i] * m[, j]
      for (i in seq_len(n)) {
        if (!is.finite(size[i]) || size[i] <= 0) next
        P <- tryCatch(solve(matrix(C[i, , ], D)), error = function(e) NULL)
        out[i, ] <- if (is.null(P)) 0 else 1 / sqrt(pmax(diag(P), 0))
      }
    }
    out[!(size > 0.05) | !is.finite(out)] <- Inf
    out
  }
  if (length(disc) == 0) return(one(seq_len(nrow(Z))))
  key <- apply(Z[, disc, drop = FALSE], 1, paste, collapse = " ")
  Reduce(pmin, lapply(split(seq_len(nrow(Z)), key), one))
}

# 固定格點上要估的先驗標準差縮到比節點間距還小：先驗密度集中在一個節點上，目標函數隨標準差趨近 0 沒有上界。
# 回傳那個變數的名字，沒有就是 NULL
# 所有人共用的格點要不要搬：先驗的標準差是放格點時的 2.5 倍以上、0.4 倍以下，或平均移動超過兩個標準差，
# 就搬到估計值的位置。標準差小到節點之間量不到時（格點上目標函數沒有上界，估計值不能用），從起始值、
# 標準差八分之一的格點重來
grid_replace <- function(cm, plan, setup, values, base, init) {
  if (!isTRUE(setup$prior_varies) || is.null(setup$grid_z)) return(NULL)
  moved <- small <- FALSE
  for (p in setup$parts) {
    if (p$discrete || !p$block$update %in% c("normal", "mh")) next
    k <- p$block$prior_decl
    then <- decl_args(cm, k, base)
    now <- decl_args(cm, k, values)
    if (min(now$sd) < 0.7 * mean(then$sd) * pi / sqrt(setup$n_nodes[[p$var]] + 0.5)) {
      arg <- jaba.graph::ir_dist_args(cm$ir$decls[[k]])$sd
      v <- scale_leaf(cm, arg, cm$latent$quadrature)
      to <- rep_len(then$sd / 8, cm$ir$decls[[k]]$n_rows)
      new <- if (!is.null(v)) solve_scale(cm, k, arg, plan[[v]], to, base)
      if (is.null(new)) return(NULL)
      base <- new
      small <- TRUE
    } else if (max(now$sd) > 2.5 * mean(then$sd) || max(now$sd) < 0.4 * mean(then$sd) ||
      max(abs(now$mean - mean(then$mean))) > 2 * mean(then$sd)) {
      moved <- TRUE
    }
  }
  if (small) {
    from <- init
    prior <- unique(unlist(lapply(setup$prior_list, \(p) all.vars(cm$ir$decls[[p$decl]]$rhs))))
    from[intersect(prior, setup$params)] <- base[intersect(prior, setup$params)]
    list(base = base, from = from)
  } else if (moved) {
    list(base = values, from = values)
  }
}

grid_collapsed <- function(cm, setup, values) {
  if (!isTRUE(setup$prior_varies)) return(NULL)
  for (p in setup$parts) {
    if (p$discrete || !p$block$update %in% c("normal", "mh")) next
    base <- mean(decl_args(cm, p$block$prior_decl, setup$grid_base %||% cm$values)$sd)
    now <- min(decl_args(cm, p$block$prior_decl, values)$sd)
    if (now < 0.7 * base * pi / sqrt(setup$n_nodes[[p$var]] + 0.5)) return(p$var)
  }
  NULL
}

# 適應式格點只有一維會自動加密，到 63 個節點為止。二維不加密：斜率很大的 ML 解加密後會被假的階梯解吸走，
# 改由 cond_se() 在密的格點上比標準誤（warn_grid_se()）
grid_limit <- function(setup) {
  D <- length(setup$cont_cols)
  if (!isTRUE(setup$adaptive)) most_nodes(D, isTRUE(setup$kinks)) else if (D == 1) 63L else 0L
}

grid_can_grow <- function(setup) any(!setup$n_nodes_user & setup$n_nodes < grid_limit(setup))

# 要加密到幾個節點；夠密、使用者指定了節點數、或已經到上限時回傳 NULL
grid_more <- function(setup, chk) {
  if (is.null(chk) || chk$collapsed || !grid_can_grow(setup)) return(NULL)
  top <- grid_limit(setup)
  # 適應式的節點少，加密很便宜，所以要求嚴一點
  wide <- !(chk$spacing <= 1.5) | isTRUE(abs(chk$change) > if (isTRUE(setup$adaptive)) 1e-3 else 0.1)
  grow <- wide & !setup$n_nodes_user & chk$n_nodes < top
  if (!any(grow)) return(NULL)
  n <- chk$n_nodes
  # 模型裡寫的 points 太少時，至少用這個模型的預設
  n[grow] <- pmin(top, pmax(chk$need, chk$finer, setup$n_nodes_base %||% 0L))[grow]
  n
}

# 同一個模型換成另一個 setup 的格點。合併過的 setup 只留代表的單位
swap_grid <- function(setup, grid) {
  for (w in c("nodes", "z_nodes", "log_prior_nodes", "grid_z", "logw", "n_nodes", "bifactor", "grid_base")) setup[w] <- grid[w]
  if (!is.null(setup$node_array)) {
    setup$node_array <- if (is.null(setup$rep)) grid$node_array else grid$node_array[setup$rep, , , drop = FALSE]
  }
  setup
}

# ECM 沒有用 ALD 的常態混合：有 ALD 子宣告的常態區塊改用數值牛頓步。
# 有積分變數時改用密的固定格點並檢查（default_nodes()、grid_check()）；沒有時目標函數本身有折點，牛頓步可能停在折點上
ald_blocks_numeric <- function(plan, cm = NULL) {
  plan <- curve_blocks_numeric(plan)
  has_ald <- vapply(plan, \(b) any(vapply(b$children, \(ch) identical(ch$type, "ald"), logical(1))), logical(1))
  for (v in names(plan)[has_ald]) if (plan[[v]]$update == "normal") plan[[v]]$update <- "mh"
  if (!is.null(cm) && any(has_ald) && !any(names(plan)[has_ald] %in% cm$latent$quadrature)) {
    warning("jaba: an asymmetric Laplace likelihood has kinks, and ECM can stop at one of them before the maximum; ",
      "try several `init`, or use cond_gibbs()", call. = FALSE)
  }
  plan
}

# 一個階段的 ECM（固定的節點）
# 適應式積分：每個人的格點移到目前的事後平均與共變數，再跑一個階段。
# 每個階段內單調；參數不再變動（或到 max_phases）就停。不是適應式時只有一個階段
ecm_phases <- function(cm, plan, setup, init, adapt, max_phases, max_iter, tol, accelerate, newton, cm_steps, still = 1e-5, near_zero = list()) {
  # near_zero：最好是 0 的標準差（變數名 -> 元素），縮到很小之後固定，等其他參數停了再看一次
  full <- list(cm = cm, plan = plan)
  tol_u <- setup$laplace$tol
  hold <- function(values) {
    cm <<- full$cm
    plan <<- full$plan
    for (v in names(near_zero)) {
      now <- values[[v]]
      now[free_mask(cm, v, length(now))] <- NA
      now[near_zero[[v]]] <- values[[v]][near_zero[[v]]]
      cm$fixed[[v]] <<- now
      plan[[v]]$free <<- is.na(as.vector(now))
    }
    # 積分變數的標準差很小時，log det(H) 隨 u 變得很快：u 要解得更準，目標函數才不會上下跳 1e-5
    setup$laplace$tol <<- if (length(near_zero) > 0) 1e-16 else tol_u
  }
  if (length(near_zero) > 0) hold(init)
  phases <- list()
  begins <- numeric()
  n_escape <- n_before <- n_zero <- climbed <- n_shrink <- 0
  if (!is.null(setup$ctx)) {
    setup$ctx$nodes <- setup$nodes
    setup$ctx$latent <- setup$latent
    init <- enforce_fixed(cm, check_values(cm, init, ctx_hook(setup$ctx, "on_fit_begin", init), "on_fit_begin"))
  }
  # max_iter 是所有階段合計
  left <- max_iter
  repeat {
    if (isTRUE(setup$adaptive)) {
      if (length(near_zero) > 0) init <- laplace_follow(cm, setup, init)
      setup <- adapt(cm, setup, init)
      # 每個人自己的節點：一維時是單位 × 節點的矩陣，和 ctx$weights 同樣的形狀
      if (!is.null(setup$ctx)) {
        d <- dim(setup$node_array)
        setup$ctx$nodes <- if (d[3] == 1) matrix(setup$node_array, d[1], d[2]) else setup$node_array
      }
    }
    if (!is.null(setup$ctx)) setup$ctx$phase <- length(phases) + 1L
    fit <- ecm_run(cm, plan, setup, init, left, tol, accelerate, newton, cm_steps)
    left <- left - fit$iterations
    begins <- c(begins, fit$objective[1])
    phases[[length(phases) + 1]] <- list(objective = utils::tail(fit$objective, 1), iterations = fit$iterations,
      n_steps = fit$n_steps, n_accepted = fit$n_accepted, stale = fit$stale)
    if (!isTRUE(setup$adaptive) || isTRUE(setup$ctx$stop)) break
    # 標準差連著三個階段都是 0：回不來了，重放格點只是在捨入誤差裡打轉
    n_zero <- if (length(fit$unbounded) > 0) n_zero + 1 else 0
    if (n_zero == 3) break
    sized <- with_units(plan[setup$params], setup$unit)
    u_new <- ecm_pack(sized, fit$values)
    u_old <- ecm_pack(sized, init)
    same_inf <- is.infinite(u_new) & is.infinite(u_old) & sign(u_new) == sign(u_old)
    diff_u <- ifelse(same_inf, 0, abs(u_new - u_old))
    change <- if (length(diff_u) == 0) 0 else max(diff_u)
    n_full <- sum(!vapply(phases, `[[`, logical(1), "stale"))
    # 也看這個階段讓目標函數增加多少：不到 tol 就是已經停了
    gain <- utils::tail(fit$objective, 1) - fit$objective[1]
    settled <- isTRUE(gain < tol) || (change < still && isTRUE(gain < 1e-4))
    if (n_escape < 10 && left >= 1) {
      better <- latent_escape(cm, setup, plan, fit, adapt, stopped = !fit$stale && settled)
      if (!is.null(better)) {
        n_escape <- n_escape + 1
        n_before <- n_full
        init <- better
        next
      }
    }
    if (!is.null(setup$laplace) && n_shrink < 8 && left >= 1 && isTRUE(gain < 0.1) && (length(near_zero) == 0 || !fit$stale && settled)) {
      small <- laplace_shrink(full$cm, setup, fit$values, near_zero)
      if (small$changed) {
        n_shrink <- n_shrink + 1
        n_before <- n_full
        init <- small$values
        near_zero <- small$near_zero
        hold(init)
        next
      }
    }
    # 格點一直過時（起始值很遠，每走幾步就要重放）：只要還在往上就繼續，最後由 max_iter 停
    np <- length(phases)
    stuck <- np >= 20 * max_phases && !isTRUE(phases[[np]]$objective - phases[[np - 20]]$objective > 1e-3)
    # 重放格點之後一直比更早的階段低：斜率跑到幾億，15 個節點接不住，再重放也沒有用
    # 比的是剛放好格點時的值；一個階段走到最後時格點可能已經不準
    lost <- np > 6 && isTRUE(max(begins[seq(np - 2, np)]) < max(begins[seq_len(np - 3)]) - 1)
    if (lost) fit$converged <- FALSE
    done <- !fit$stale && settled
    # 格點放好之後每個階段還是往同一個方向走一點（3 個節點的變數，標準差小的時候）：在會跟著走的格點上直接走牛頓步
    if (!lost && !done && !stuck && !fit$stale && climbed < 3 && change > 1e-3 && n_full - n_before >= 3 && newton && accelerate && left >= 1) {
      climbed <- climbed + 1
      up <- tryCatch(climb_moving(cm, plan, setup, fit$values), error = function(e) NULL)
      if (!is.null(up)) {
        n_before <- n_full
        init <- up
        next
      }
    }
    if (lost || done || n_full - n_before >= max_phases || stuck) break
    if (left < 1) {
      fit$converged <- FALSE
      break
    }
    init <- fit$values
    # 每個階段只走得了幾步、離最大值還遠：在觀察資料的目標函數上走幾步牛頓，每次求值都重放格點
    if (np %in% (8 * 2^(0:6)) && newton && accelerate && fit$stale && isTRUE(begins[np] >= max(begins) - 1)) {
      init <- tryCatch(climb_moving(cm, plan, setup, init), error = function(e) NULL) %||% init
    }
  }
  # 最後一個階段參數還動了多少：格點放在階段開始的位置，動得多時格點不在估計值上
  fit$grid_lag <- if (isTRUE(setup$adaptive) && is.null(setup$ctx)) change else 0
  if (length(near_zero) > 0) fit[c("near_zero", "cm", "plan")] <- c(list(near_zero), full)
  fit$phases <- do.call(rbind, lapply(phases, as.data.frame))
  for (k in c("iterations", "n_steps", "n_accepted")) fit[[k]] <- sum(fit$phases[[k]])
  fit
}

# EM 會停住、但不是極大點的兩個地方，都和積分變數的先驗有關（起始值離得很遠時才走得到，例如資料的單位很大或很小）：
#   1. 先驗的標準差遠小於資料看得出的範圍：每個人的事後分配就是先驗，E 步給不出訊息。把標準差放大 10、100、... 倍
#   2. 標準差很大，積分變數的平均和先驗的平均差很多：平均與截距互相抵消，每一步只走一點點。整組平移那個差
# 換了參數後重放格點，用觀察資料的目標函數比。有更高的點就回傳那裡的參數值，沒有就是 NULL
# 還沒停的時候（stopped = FALSE）只看明顯的第 2 種
latent_escape <- function(cm, setup, plan, fit, adapt, stopped = TRUE) {
  if (!isTRUE(setup$joint) || !is.null(setup$ctx)) return(NULL)
  values <- fit$values
  value_at <- function(v) {
    out <- tryCatch({
      s <- adapt(cm, setup, v)
      s$stack_cache <- new.env(parent = emptyenv())
      s$stack_init <- v
      ecm_objective(cm, s, v)$value
    }, error = function(e) -Inf)
    if (is.finite(out)) out else -Inf
  }
  s0 <- setup
  s0$stack_cache <- new.env(parent = emptyenv())
  s0$stack_init <- values
  W <- ecm_objective(cm, s0, values)$weights
  W <- W / rowSums(W)
  eta <- node_values(setup, nrow(W))
  m <- latent_posterior_mean(setup, W)
  at_mean <- set_joint(setup, values, m)
  best <- top <- need <- NULL
  try_at <- function(v) {
    # 舊的格點可能已經不準，所以現在的點也重放格點再算
    if (is.null(top)) {
      top <<- value_at(values)
      need <<- if (is.finite(top)) top + 1e-6 * (1 + abs(top)) else top
    }
    v <- enforce_fixed(cm, v)
    new <- value_at(v)
    if (new > need) {
      best <<- v
      need <<- new
    }
    new
  }
  for (i in seq_along(setup$parts)) {
    p <- setup$parts[[i]]
    if (p$discrete || !p$block$update %in% c("normal", "mh")) next
    k <- p$block$prior_decl
    a <- decl_args(cm, k, at_mean)
    unit <- setup$row_unit[[as.character(k)]]
    r <- (m[unit, p$cols] - a$mean) / a$sd
    psd <- sqrt(pmax(rowSums(W * eta[, , p$cols]^2) - m[, p$cols]^2, 0))[unit] / a$sd
    if (anyNA(r) || anyNA(psd)) next
    if (stopped && min(psd) > 0.999) {
      up <- Filter(\(v) identical(plan[[v]]$support, c(0, Inf)), intersect(all.vars(jaba.graph::ir_dist_args(cm$ir$decls[[k]])$sd), setup$params))
      for (v in up) for (e in 1:8) {
        if (try_at(replace(values, v, list(values[[v]] * 10^e))) < top - 1) break
      }
    }
    if (abs(mean(r)) > if (stopped) 0.01 else 0.5) {
      shift <- mean(m[unit, p$cols] - a$mean)
      for (v in utils::head(Filter(\(v) all(is.infinite(plan[[v]]$support)) && plan[[v]]$update %in% grid_updates, setup$params), 10)) {
        for (sign in c(1, -1)) try_at(replace(values, v, list(values[[v]] + sign * shift)))
      }
    }
  }
  best
}

# 適應式格點過時了沒有：每個人的事後平均相對這個階段開始時移動超過半個標準差，或標準差變了 1.5 倍以上。
# 格點固定、先驗的變異數卻一直縮小時，數值積分會失真（先驗密度集中在某個節點上，目標函數沒有上界），
# 所以要在走遠之前換格點。只用在會移動的格點：列舉的離散變數與固定格點不換
grid_stale <- function(setup, weights, shift = 0.5, ratio = 1.5) {
  arr <- setup$node_array
  if (!isTRUE(setup$adaptive) || is.null(arr) || is.null(weights) || length(dim(arr)) != 3 ||
    !identical(dim(arr)[1:2], dim(weights))) {
    return(\(state) FALSE)
  }
  moments <- function(W) {
    if (!is.null(setup$freq)) W <- W / setup$freq
    lapply(seq_len(dim(arr)[3]), \(d) {
      x <- arr[, , d]
      m <- rowSums(W * x)
      list(m = m, sd = sqrt(pmax(rowSums(W * x^2) - m^2, 0)))
    })
  }
  first <- moments(weights)
  function(state) {
    if (any(is.nan(state$weights))) return(TRUE)
    now <- moments(state$weights)
    any(mapply(\(a, b) {
      r <- b$sd / a$sd
      any(abs(b$m - a$m) > shift * a$sd | r > ratio | r < 1 / ratio, na.rm = TRUE)
    }, first, now))
  }
}

# 參數重合的類別：類別 k、l 的參數相同時，每個單位的後驗比 w_ik / w_il 都相同。回傳各組的類別編號
same_class_groups <- function(w, tol = 1e-4) {
  avg <- colMeans(w)
  ok <- which(avg > 1e-8)
  r <- sweep(w[, ok, drop = FALSE], 2, avg[ok], "/")
  group <- -seq_len(ncol(w))
  for (k in seq_along(ok)) {
    if (group[ok[k]] > 0) next
    d <- apply(abs(r - r[, k]), 2, max)
    group[ok[d < tol * max(1, max(r[, k]))]] <- ok[k]
  }
  unname(Filter(\(g) length(g) > 1, split(seq_along(group), group)))
}

class_pairs <- function(groups) unlist(lapply(groups, \(g) utils::combn(g, 2, paste, collapse = "-")))

show_class_groups <- function(groups) paste(vapply(groups, paste, "", collapse = " and "), collapse = "; ")

climb_moving <- function(cm, plan, setup, values) {
  if (isTRUE(setup$kinks) || !is.null(setup$laplace) || !is.null(setup$ctx) || !is.null(setup$bifactor) || length(setup$custom) > 0) return(NULL)
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- values
  blocks <- with_units(plan[setup$params], setup$unit)
  m <- marginal_frame(cm, setup, blocks, values, with_jacobian = FALSE)
  if (m$p == 0 || m$p > 200) return(NULL)
  # 曲率在停住的格點上算（Louis 的公式），梯度與目標函數每次都重放格點
  m$hessian <- \(u) frozen_hessian(cm, setup, blocks, m, u, m$lp(u)$setup)
  if (m$p <= 40 && narrow_latent(cm, setup, values)) m <- plain_differences(m, unlist(lapply(blocks, free_is_linear))[!is.na(unlist(m$index))])
  out <- newton_climb(m, n = 6, max_eval = 1000)
  if (!is.null(out)) attr(out, "at") <- NULL
  out
}
ecm_run <- function(cm, plan, setup, init, max_iter, tol, accelerate, newton = TRUE, cm_steps = 1) {
  prior <- if (setup$use_prior) "map" else "ml"
  # 積分變數在所有節點上的值只由格點決定，整個 ECM 階段共用（一次求值所有節點）
  if (!is.null(setup$latent) || isTRUE(setup$joint)) {
    # 整欄堆疊（列 × 節點）要用時才建（stacked_of()），全走仿射快速路徑的模型不配置
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- init
  }
  # 沒有範圍的參數用自己的單位（R/scale.R）
  # ecm_phases() 固定在 0 旁邊的標準差沒有步驟，它的先驗仍然在目標函數裡
  moves <- Filter(\(b) any(b$free %||% TRUE), plan[setup$params])
  blocks <- laplace_blocks(with_units(lapply(moves, ecm_filter_block, setup = setup), setup$unit), setup)
  # 每一列在目標函數裡剛好算一次；不是的話寧可停下來，也不給漏掉資料的估計值
  used <- ecm_rows_used(cm, setup)
  if (any(abs(used$used - used$times) > 1e-6 * used$times)) {
    k <- which.max(abs(used$used - used$times))
    stop(sprintf("jaba: internal error: %g of the %d rows of `%s` are in the objective. Please report this model; cond_gibbs() can fit it",
      used$used[k], used$times[k], used$target[k]), call. = FALSE)
  }
  ctx <- setup$ctx
  trial_env <- new.env(parent = emptyenv())
  trial_env$active <- FALSE
  setup$trial_env <- trial_env
  # 怎麼走都不變的元素（diff_pair()），整個階段共用
  setup$sizes <- new.env(parent = emptyenv())
  # 一個狀態：值、目標函數、節點權重（下一次 E 步直接用）
  evaluate <- function(values) {
    o <- ecm_objective(cm, setup, values)
    list(values = o$values %||% values, objective = o$value, weights = o$weights, x = o$x)
  }
  cm_list <- ecm_steps(cm, setup, blocks, cm_steps)
  hook_checked <- function(hook, before) {
    enforce_fixed(cm, check_values(cm, before, ctx_hook(ctx, hook, before), hook))
  }
  # 一輪 ECM：用狀態裡的權重做 E 步，依計畫順序跑 CM 步
  step <- function(state, trial = FALSE) {
    trial_env$active <- trial
    laplace_use(setup, state)
    on.exit(trial_env$active <- FALSE, add = TRUE)
    values <- state$values
    if (is.null(ctx)) {
      for (s in cm_list) values <- s$run(values, cm_weights(state))
      return(evaluate(values))
    }
    ctx$iter <- ctx$iter + 1L
    ctx$weights <- state$weights
    ctx$objective <- state$objective
    values <- hook_checked("on_iter_begin", values)
    for (s in cm_list) {
      ctx$step <- s$name
      values <- hook_checked("on_step_begin", values)
      values <- hook_checked("on_step_end", s$run(values, cm_weights(state)))
    }
    new <- evaluate(values)
    ctx$step <- "(E)"
    ctx$weights <- new$weights
    ctx$objective <- new$objective
    # 回呼改了值就要重算權重與目標函數
    after <- hook_checked("on_iter_end", values)
    if (identical(after, values)) new else evaluate(after)
  }
  halt <- function() isTRUE(ctx$stop)
  toward_boundary <- character()
  n_leave <- 0
  climbs <- 0
  # 走得慢時（截距與斜率幾乎完全相關、變異數很小），在觀察資料的目標函數上走幾步牛頓。第 25、50、100、... 次迭代試一次
  climb <- function(state) {
    if (!newton || !accelerate || isTRUE(setup$kinks) || !is.null(setup$laplace) || !is.null(ctx) || !is.null(setup$bifactor) || length(setup$custom) > 0) return(NULL)
    fixed <- setup
    fixed$adaptive <- FALSE
    m <- marginal_frame(cm, fixed, blocks, state$values, with_jacobian = FALSE)
    if (m$p == 0 || m$p > 200) return(NULL)
    values <- newton_climb(m, n = 4, max_eval = 1000)
    if (is.null(values)) return(NULL)
    # 格點涵蓋不到那裡時少走一點
    u0 <- ecm_pack(blocks, state$values)
    u1 <- ecm_pack(blocks, values)
    ok <- is.finite(u0) & is.finite(u1)
    for (part in c(1, 0.5, 0.2, 0.05)) {
      new <- evaluate(if (part == 1) values else ecm_unpack(blocks, ifelse(ok, u0 + part * (u1 - u0), u0), state$values))
      if (isTRUE(new$objective > state$objective) && !stale(new)) return(new)
    }
    NULL
  }
  jump <- function(state, history) {
    climbs <<- climbs + 1
    if (climbs %in% 2^(0:10)) {
      j <- tryCatch(climb(state), error = function(e) NULL)
      if (!is.null(j)) return(j)
    }
    # 一個元素往無窮遠漂時不會停下來，其他停在界上的元素不等到停了才看
    if (n_leave < 6) {
      n_leave <<- n_leave + 1
      j <- leave_bound(cm, setup, blocks, state, evaluate, 0.01)$state
      if (!is.null(j)) return(j)
    }
    j <- jump_to_bounds(blocks, state, history, evaluate)
    if (is.null(j) && newton) {
      j <- newton_on_drift(blocks, state, history, evaluate)
      if (!is.null(j)) toward_boundary <<- union(toward_boundary, drifting_elements(blocks, history))
    }
    j
  }
  # 目標函數不再變動時看一階條件。還有元素能往上走就從那裡繼續，走不動就不算收斂
  settle <- function(state) {
    zero <- laplace_try_zero(cm, setup, blocks, state, evaluate)
    if (!is.null(zero)) return(list(state = zero, names = character()))
    laplace_use(setup, state)
    g <- first_order_gap(cm, setup, blocks, state)
    bad <- g$gap > max(1e-5, 100 * tol)
    if (!any(bad)) return(leave_bound(cm, setup, blocks, state, evaluate, max(1e-5, 100 * tol)))
    new <- evaluate(enforce_fixed(cm, g$values))
    list(state = if (is.finite(new$objective) && new$objective > state$objective) new, names = names(g$gap)[bad])
  }
  start <- evaluate(init)
  stale <- grid_stale(setup, start$weights)
  # laplace() 且積分變數的標準差很小時，u 動一點，節點就接不住，目標函數大幅下降。從那裡重放格點會離開極大點，
  # 所以只走一部分，走到節點還接得住、目標函數不下降的地方。都不行時留在原來的點
  keep_near <- if (!is.null(setup$laplace)) function(old, new) {
    if (!stale(new) || isTRUE(new$objective >= old$objective)) return(NULL)
    u0 <- ecm_pack(blocks, old$values)
    u1 <- ecm_pack(blocks, new$values)
    ok <- is.finite(u0) & is.finite(u1)
    for (part in 0.5^(1:8)) {
      s <- tryCatch(evaluate(ecm_unpack(blocks, ifelse(ok, u0 + part * (u1 - u0), u0), old$values)), error = function(e) NULL)
      if (isTRUE(s$objective > old$objective) && !stale(s)) return(s)
    }
    old
  }
  # 標準差（尺度）縮到幾乎是 0。目標函數往下掉時是捨入誤差；還在往上時，縮到 scale_floor() 以下又繼續縮就不會回來了
  degenerate <- function(old, new) {
    if (length(sunk_scales(cm, setup, new$values)) > 0) return(TRUE)
    if (went_down(old, new)) return(length(zero_scales(cm, setup, old$values, old$weights)) > 0)
    size <- scale_sizes(cm, setup, new$values)
    low <- size < scale_floor(cm, setup)[names(size)]
    any(low) && any((size < scale_sizes(cm, setup, old$values)[names(size)])[low])
  }
  direct <- !identical(setup$algorithm %||% "ecm", "ecm")
  run <- if (direct) {
    newton_run(cm, setup, blocks, start, step, evaluate, max_iter, tol, settle, degenerate)
  } else if (accelerate) {
    ecm_squarem(start, step, evaluate, blocks, max_iter, tol, jump, stale, halt, settle, degenerate, keep_near)
  } else {
    ecm_plain(start, step, max_iter, tol, \(v) ecm_pack(blocks, v), jump, stale, halt, settle, degenerate)
  }
  final <- run$state
  # 壓縮過：權重除掉人數。以類為單位算完平均與標準差，最後才展開回每個人
  weights <- if (is.null(setup$freq)) final$weights else final$weights / setup$freq
  out <- list(
    weights = weights,
    values = final$values,
    objective = run$trace,
    iterations = length(run$trace) - 1,
    n_steps = run$n_steps,
    n_accepted = run$n_accepted,
    converged = run$converged,
    stale = run$stale,
    not_stationary = run$not_stationary,
    unbounded = held_origin(cm, union(zero_scales(cm, setup, final$values, final$weights), sunk_scales(cm, setup, final$values))),
    rows_used = ecm_rows_used(cm, setup),
    drifting = if (run$converged) character() else drifting_elements(blocks, run$history),
    at_bounds = c(elements_at_bounds(blocks, final$values), elements_at_limits(blocks, final$values)),
    at_limits = elements_at_limits(blocks, final$values),
    toward_boundary = if (is.null(setup$laplace)) toward_boundary else setdiff(toward_boundary, laplace_inside(cm, setup, final$values)),
    history = run$history,
    accelerate = accelerate && !direct,
    algorithm = setup$algorithm %||% "ecm",
    prior = prior,
    setup = setup,
    cm = cm,
    plan = plan
  )
  if (isTRUE(setup$discrete)) {
    out$posterior <- weights
    colnames(out$posterior) <- setup$nodes[, 1]
    # 每個人的類別事後機率都一樣：各類的參數相同，資料分不出類別。等類別的起始值讓 ECM 每一步都保持
    # 對稱，停在這一點而且回報收斂（梯度是 0，但不是極大點）
    spread <- if (nrow(weights) > 1 && ncol(weights) > 1) max(apply(weights, 2, \(x) max(x) - min(x))) else NA_real_
    out$identical_classes <- is.finite(spread) && spread < 1e-8
    if (out$identical_classes) {
      out$converged <- FALSE
      warning("jaba: every unit has the same class probabilities, so the classes are identical. ECM stops at this ",
        "symmetric point when it starts from equal classes, and it is not a maximum. Give `init` with different ",
        "values per class (for example a high and a low probability). The fit has converged = FALSE.", call. = FALSE)
    } else if (ncol(weights) > 2 && nrow(weights) > 1) {
      # 只有一部分的類別重合（例如三類裡的兩類）。有些模式本來就分不出某些類別（例如 DINA 的 Q 矩陣分不開
      # 兩種組型），和估計值無關：把參數打散後仍然重合的不算。打散量用固定數列，不動使用者的亂數
      same <- same_class_groups(weights)
      if (length(same) > 0) {
        u <- ecm_pack(blocks, final$values)
        moved <- tryCatch(ecm_unpack(blocks, u + 0.05 * pmax(1, abs(u)) * cos(2.4 * seq_along(u)), final$values),
          error = \(e) NULL)
        w2 <- if (is.null(moved)) NULL else tryCatch(evaluate(moved)$weights, error = \(e) NULL)
        by_design <- if (is.matrix(w2) && all(is.finite(w2))) class_pairs(same_class_groups(w2)) else class_pairs(same)
        same <- Filter(\(g) !all(class_pairs(list(g)) %in% by_design), same)
      }
      out$same_classes <- same
      if (length(same) > 0) {
        warning(sprintf(paste0("jaba: classes %s have the same parameters, so this is a solution with fewer classes. ",
          "ECM keeps classes equal when they start equal. Give `init` with different values for them. If they still ",
          "coincide, the data support fewer classes."), show_class_groups(same)), call. = FALSE)
      }
    }
  } else if (!is.null(setup$latent)) {
    eta <- node_values(setup, nrow(weights))
    out$eap <- sapply(seq_len(dim(eta)[3]), \(j) rowSums(weights * eta[, , j]))
    out$psd <- sqrt(pmax(sapply(seq_len(dim(eta)[3]), \(j) rowSums(weights * eta[, , j]^2)) - out$eap^2, 0))
    out$eap <- matrix(out$eap, nrow(weights))
    out$psd <- matrix(out$psd, nrow(weights))
    if (!is.null(setup$freq)) {
      out$weights <- weights[setup$pattern, , drop = FALSE]
      out$eap <- out$eap[setup$pattern, , drop = FALSE]
      out$psd <- out$psd[setup$pattern, , drop = FALSE]
    }
    if (ncol(out$eap) == 1) {
      out$eap <- as.vector(out$eap)
      out$psd <- as.vector(out$psd)
    }
  }
  structure(out, class = "jaba_cond_ecm")
}

# 一輪 ECM 的 CM 步，照執行順序排好。每個步驟是 list(name, update, vars, run)，run(values, weights) 回傳新的值。
# 同一題的斜率與截距（切點）合成一組，一步解完整的牛頓方程（cm_newton_group()），排在組裡第一個區塊的位置。
# 使用者的步驟（setup$custom）排在它取代的第一個區塊的位置；沒有取代任何區塊的排在最後
closed_cm <- c("normal", "lasso", "gamma", "invgamma", "dirichlet", "mvnormal", "invwishart", "wishart", "beta")

ecm_steps <- function(cm, setup, blocks, cm_steps = 1) {
  custom <- setup$custom %||% list()
  own <- own_blocks(blocks, custom)
  groups <- Filter(\(g) g$D > 1, mh_groups(cm, own))
  grouped <- unlist(lapply(groups, `[[`, "vars"))
  curvature <- new.env(parent = emptyenv())
  first <- vapply(custom, \(s) (s$replaces %||% NA_character_)[1], character(1))
  steps <- list()
  add <- function(name, update, run, vars = name) {
    steps[[length(steps) + 1]] <<- list(name = name, update = update, vars = vars, run = run)
  }
  add_group <- function(g) {
    add(paste(g$vars, collapse = "+"), "newton_group", vars = g$vars,
      run = \(values, weights) cm_newton_group(cm, setup, g, values, weights, curvature, cm_steps))
  }
  add_block <- function(b) {
    update <- switch(b$update,
      normal = cm_normal, lasso = cm_lasso, gamma = , invgamma = cm_gamma, dirichlet = cm_dirichlet,
      mvnormal = cm_mvnormal, invwishart = , wishart = cm_mat, beta = cm_beta,
      \(cm, setup, b, values, weights) cm_newton(cm, setup, b, values, weights, n_steps = cm_steps))
    add(b$var, if (b$update %in% closed_cm) b$update else "newton",
      run = \(values, weights) enforce_fixed(cm, update(cm, setup, b, values, weights)))
  }
  for (b in blocks) {
    for (s in custom[!is.na(first) & first == b$var]) steps[[length(steps) + 1]] <- custom_ecm_step(cm, setup, s)
    if (!b$var %in% names(own)) next
    if (b$var %in% grouped) {
      for (g in Filter(\(g) g$vars[1] == b$var, groups)) add_group(g)
    } else {
      add_block(b)
    }
  }
  for (s in custom[is.na(first)]) steps[[length(steps) + 1]] <- custom_ecm_step(cm, setup, s)
  put_in_order(steps, attr(custom, "order"))
}

# 收斂的第二個條件（一階條件）。權重固定時，期望目標的導數就是邊際目標的導數（EM 的恆等式），所以只要在每個
# 區塊多算幾次期望目標。每個元素的缺口是「一步牛頓能讓目標增加多少」，和參數的單位無關。
# 在界上的元素，無界尺度的導數一定是 0：改在原尺度往界內試幾個點（單邊的條件）。
# 回傳 gap（有名字的向量）與 values（每個元素各自往上走之後的值）。只看有逐元素期望目標的區塊，
# 其他的（Dirichlet、共變數矩陣）是精確的最大值
first_order_gap <- function(cm, setup, blocks, state, h = 1e-4) {
  values <- state$values
  gap <- numeric()
  for (b in blocks) {
    n <- b$n_elem
    if (!b$update %in% grid_updates || length(b$mvn_children) > 0 || n == 0) next
    x <- as.numeric(values[[b$var]])
    unit <- b$unit %||% seq_len(n)
    pos <- rep_len(b$pos %||% 1L, n)
    free <- rep_len(b$free %||% TRUE, n)
    f <- function(x) {
      v <- values
      v[[b$var]][] <- x
      out <- if (is.null(b$unit)) expected_block_target(cm, setup, b, v, cm_weights(state)) else expected_unit_target(cm, setup, b, v, cm_weights(state))
      out[is.nan(out)] <- -Inf
      out
    }
    f0 <- f(x)
    out <- numeric(n)
    # 試 e 這些元素的新值，留下變高的
    try_at <- function(e, x_new) {
      x1 <- replace(x, e, x_new)
      f1 <- f(x1)
      gain <- (f1 - f0)[unit[e]]
      up <- is.finite(f1[unit[e]]) & is.finite(gain) & gain > 0
      if (!any(up)) return(numeric(length(e)))
      x[e[up]] <<- x_new[up]
      f0 <<- f(x)
      ifelse(up, gain, 0)
    }
    for (p in unique(pos)) {
      e <- which(pos == p & free & is.finite(f0[unit]))
      if (length(e) == 0) next
      u <- elem_to_free(b, x)
      back <- \(at, w) from_free(if (is.null(b$size)) w else w * b$size[at], sup_at(b$support, at))
      inside <- e[is.finite(u[e])]
      if (length(inside) > 0) {
        d <- diff_pair(\(w) f(replace(x, inside, back(inside, w)))[unit[inside]], u[inside], f0[unit[inside]], h)
        step <- newton_move(d$grad, d$hess, u[inside], sup_at(b$support, inside), cap = 1)
        gain <- abs(d$grad * step) / 2
        # 兩邊都比較低（含 lasso 的尖點）就是極大
        gain[!is.finite(gain) | pmax(d$fp, d$fm) <= f0[unit[inside]]] <- 0
        out[inside] <- gain
        if (any(gain > 1e-6)) {
          for (k in 1:12) {
            todo <- gain > 1e-6
            if (!any(todo)) break
            got <- try_at(inside[todo], back(inside[todo], u[inside[todo]] + step[todo]))
            gain[which(todo)[got > 0]] <- 0
            step <- step / 2
          }
        }
      }
      for (side in 1:2) {
        s <- rep_len(sup_side(b$support, side), n)
        near <- e[is.finite(s[e]) & abs(x[e] - s[e]) < 1e-6 * pmax(1, abs(s[e]))]
        if (length(near) == 0) next
        width <- abs(rep_len(sup_side(b$support, 3 - side), n) - s)[near]
        width <- ifelse(is.finite(width), width, pmax(1, abs(s[near])))
        for (d in c(1e-4, 1e-3, 1e-2, 0.1, 0.5)) {
          got <- try_at(near, s[near] + (if (side == 1) d else -d) * width)
          out[near] <- out[near] + got
        }
      }
    }
    values[[b$var]][] <- x
    gap <- c(gap, stats::setNames(out, block_names(b, length(x))))
  }
  list(gap = gap, values = values)
}

# 一次只看一個元素的條件不夠的地方：a * (theta - b) 的 a 在下界 0 時，b 怎麼動概似都不變，而 b 在錯的一邊時 a 也不想
# 離開 0。所以在界上的元素讓別的參數失去斜率時，試著一起動：在界上的往裡面走一點，那些參數在這裡重新找最大值，
# 目標函數變高就從那裡繼續。先一起試，沒有變高再一個一個試。走多遠看同一個區塊其他元素離界的距離，和單位無關。
# 回傳 list(state, names)，沒有更好的點就是 NULL
leave_bound <- function(cm, setup, blocks, state, evaluate, min_gain, max_alone = 30) {
  usable <- Filter(\(b) b$update %in% grid_updates && length(b$mvn_children) == 0 && b$n_elem > 0, blocks)
  is_open <- \(b) all(sup_open(b$support))
  sizes <- setup$param_size %||% param_sizes(cm)$size
  edges <- list()
  for (b in Filter(Negate(is_open), usable)) {
    x <- as.numeric(state$values[[b$var]])
    start <- as.numeric(cm$values[[b$var]])
    for (side in 1:2) {
      s <- rep_len(sup_side(b$support, side), b$n_elem)
      has <- is.finite(s)
      if (!any(has)) next
      far <- abs(x - s)
      # 大小看資料與模型（R/scale.R），不看其他元素現在的值：有一題的斜率很大時，其他題還是在範圍裡
      ref <- pmax(sizes[[b$var]], stats::median(abs(start - s)[has]))
      ref <- pmin(ref, abs(rep_len(sup_side(b$support, 3 - side), b$n_elem) - s) / 2)
      e <- which(has & far < 1e-3 * ref & rep_len(b$free %||% TRUE, b$n_elem))
      if (length(e) > 0) {
        edges[[length(edges) + 1]] <- data.frame(var = b$var, elem = e, bound = s[e], ref = (if (side == 1) ref else -ref)[e])
      }
    }
  }
  if (length(edges) == 0) return(NULL)
  edges <- do.call(rbind, edges)
  put <- function(values, edge, frac) {
    for (i in seq_len(nrow(edge))) values[[edge$var[i]]][edge$elem[i]] <- edge$bound[i] + frac * edge$ref[i]
    values
  }
  # 在界上時概似完全不看的元素（先驗不算）
  near <- put(state$values, edges, 0)
  no_prior <- setup
  no_prior$use_prior <- FALSE
  decls <- unlist(lapply(usable[unique(edges$var)], child_decls))
  lost <- Filter(\(b) {
    if (!is_open(b) || !any(child_decls(b) %in% decls)) return(FALSE)
    f <- function(x) {
      v <- near
      v[[b$var]][] <- x
      if (is.null(b$unit)) expected_block_target(cm, no_prior, b, v, cm_weights(state)) else expected_unit_target(cm, no_prior, b, v, cm_weights(state))
    }
    x <- as.numeric(near[[b$var]])
    f0 <- f(x)
    any(abs(f(x + 0.5 * pmax(b$size %||% 1, abs(x))) - f0) <= 1e-10 * (1 + abs(f0)))
  }, usable)
  if (length(lost) == 0) return(NULL)
  setup$sizes <- new.env(parent = emptyenv())
  # a * (theta - b) 的 a 縮到 0 時 b 可以跑到 1e15（兩者的乘積不變）。那裡差分量不到，從原來的大小出發
  from <- state$values
  for (b in lost) {
    x <- as.numeric(from[[b$var]])
    away <- abs(x) > 1e3 * pmax(b$size %||% 1, abs(as.numeric(cm$values[[b$var]])))
    from[[b$var]][away] <- as.numeric(cm$values[[b$var]])[away]
  }
  try_edges <- function(edge) {
    best <- NULL
    for (frac in c(0.1, 0.5)) {
      v <- put(from, edge, frac)
      for (k in 1:4) for (b in lost) v <- enforce_fixed(cm, cm_newton(cm, setup, b, v, cm_weights(state), n_steps = 5))
      new <- evaluate(v)
      if (is.finite(new$objective) && new$objective > (best$objective %||% (state$objective + min_gain))) best <- new
    }
    best
  }
  best <- try_edges(edges)
  if (is.null(best) && nrow(edges) > 1 && nrow(edges) <= max_alone) {
    for (i in seq_len(nrow(edges))) {
      best <- try_edges(edges[i, ])
      if (!is.null(best)) break
    }
  }
  if (is.null(best)) return(NULL)
  list(state = best, names = unique(unlist(lapply(seq_len(nrow(edges)), \(i) block_names(blocks[[edges$var[i]]])[edges$elem[i]]))))
}

# 每個在目標函數裡的宣告，它的每一列算了幾次。積分變數的子宣告依單位加總，讀不到單位的列會被漏掉
ecm_rows_used <- function(cm, setup) {
  decls <- unique(c(setup$latent_decls, vapply(setup$prior_list, `[[`, integer(1), "decl"),
    if (isTRUE(setup$discrete)) setup$latent_prior, setup$other_decls))
  out <- do.call(rbind, lapply(decls, \(k) {
    n <- cm$ir$decls[[k]]$n_rows
    used <- 0
    for (ch in c(setup$latent_children, lapply(setup$prior_list, \(p) list(decl = p$decl, elem = p$unit)))) {
      if (ch$decl != k || (isTRUE(setup$discrete) && k %in% setup$latent_prior)) next
      each <- (row_freq(setup, k) %||% rep(1, n)) * (if (is.null(setup$freq)) 1 else setup$freq[ch$elem])
      used <- used + sum(each[!is.na(ch$elem)])
    }
    if (k %in% setup$other_decls) used <- used + n
    if (isTRUE(setup$discrete) && k == setup$latent_prior) used <- used + length(setup$latent_prior_elem)
    data.frame(decl = k, target = cm$ir$decls[[k]]$target, times = as.numeric(setup$n_rows_full[k] %||% n), used = used)
  }))
  out
}

went_down <- function(old, new) is.finite(old$objective) && !isTRUE(new$objective >= old$objective - 1e-6 * (1 + abs(old$objective)))

ecm_plain <- function(state, step, max_iter, tol, pack, jump = NULL, stale = \(state) FALSE, halt = \() FALSE,
                      settle = \(state) NULL, degenerate = \(old, new) FALSE) {
  trace <- state$objective
  converged <- moved <- FALSE
  not_stationary <- character()
  tries <- 0
  history <- list()
  for (it in seq_len(max_iter)) {
    # 目標函數一直不是有限的數：起始值太離譜，跑再久也一樣
    if (it > 10 && !any(is.finite(trace))) break
    new <- step(state)
    trace <- c(trace, new$objective)
    history <- c(utils::tail(history, 20), list(pack(new$values)))
    if (!is.null(jump) && it %% 25 == 0) {
      j <- jump(new, history)
      if (!is.null(j)) {
        new <- j
        trace[length(trace)] <- new$objective
        history <- list()
      }
    }
    # 標準差縮到幾乎是 0：目標函數只剩下捨入誤差或沒有上界，停在前一點
    if ((it %% 5 == 0 || went_down(state, new)) && degenerate(state, new)) {
      trace <- trace[-length(trace)]
      break
    }
    done <- is.finite(new$objective) && is.finite(state$objective) && abs(new$objective - state$objective) < tol
    state <- new
    moved <- stale(state)
    if (moved || halt()) break
    if (done) {
      left <- settle(state)
      converged <- is.null(left)
      tries <- tries + 1
      if (converged || is.null(left$state) || tries > 20) {
        not_stationary <- left$names
        break
      }
      state <- left$state
      trace <- c(trace, state$objective)
      history <- list()
    }
  }
  list(state = state, trace = trace, n_steps = length(trace) - 1, n_accepted = 0L, converged = converged,
    stale = moved, history = history, not_stationary = not_stationary)
}

# SQUAREM（Varadhan 與 Roland，2008，S3 步長）。
# s0 是 x，s1 是 F(x)。每一輪先算 s2 = F(F(x))，在無界尺度上外插出 xa，
# 再跑一步 F(xa)。F(xa) 的目標函數不低於 s2 才採用，否則保留兩步普通的 ECM。
# 軌跡記的是 s1 的目標函數，所以不會下降。
ecm_squarem <- function(s0, step, evaluate, blocks, max_iter, tol, jump = NULL, stale = \(state) FALSE,
                        halt = \() FALSE, settle = \(state) NULL, degenerate = \(old, new) FALSE, keep_near = NULL) {
  not_stationary <- character()
  tries <- 0
  s1 <- step(s0)
  near <- if (!is.null(keep_near)) keep_near(s0, s1)
  if (!is.null(near)) s1 <- near
  trace <- c(s0$objective, s1$objective)
  n_steps <- 1L
  n_accepted <- 0L
  converged <- FALSE
  history <- list()
  moved <- stale(s1) || !is.null(near)
  for (it in seq_len(if (moved || halt()) 0 else max_iter)) {
    if (it > 10 && !any(is.finite(trace))) break
    s2 <- step(s1)
    n_steps <- n_steps + 1L
    near <- if (!is.null(keep_near)) keep_near(s1, s2)
    if (!is.null(near)) {
      s1 <- near
      trace <- c(trace, s1$objective)
      moved <- TRUE
      break
    }
    new_s0 <- s1
    new_s1 <- s2
    u0 <- ecm_pack(blocks, s0$values)
    u1 <- ecm_pack(blocks, s1$values)
    u2 <- ecm_pack(blocks, s2$values)
    # 落在支撐邊界上的元素（無界尺度是 ±Inf）不外插，直接用 s2 的值
    ok <- is.finite(u0) & is.finite(u1) & is.finite(u2)
    d1 <- (u1 - u0)[ok]
    d2 <- (u2 - 2 * u1 + u0)[ok]
    s_d1 <- sum(d1^2)
    s_d2 <- sum(d2^2)
    moved <- stale(s2)
    if (!moved && any(ok) && is.finite(s_d1) && is.finite(s_d2) && s_d2 > 0) {
      alpha <- min(-sqrt(s_d1 / s_d2), -1)
      # 外插到格點涵蓋不到的地方時，那裡的目標函數不可信：縮短外插（alpha = -1 就是 s2），最多四次
      for (try in 1:5) {
        ua <- u2
        ua[ok] <- u0[ok] - 2 * alpha * d1 + alpha^2 * d2
        sa <- tryCatch({
          xa <- evaluate(ecm_unpack(blocks, ua, s0$values))
          # 目標函數不是有限的點沒有權重可以走下一步
          if (is.finite(xa$objective)) list(x = xa, fx = if (stale(xa)) NULL else step(xa, trial = TRUE))
        }, error = function(e) NULL)
        if (!is.null(sa) && !is.null(sa$fx)) n_steps <- n_steps + 1L
        far <- !is.null(sa) && (is.null(sa$fx) || stale(sa$fx))
        if (!far || alpha > -1.2) break
        alpha <- (alpha - 1) / 2
      }
      if (far) sa <- NULL
      if (!moved && !is.null(sa) && is.finite(sa$fx$objective) && sa$fx$objective >= s2$objective) {
        new_s0 <- sa$x
        new_s1 <- sa$fx
        n_accepted <- n_accepted + 1L
      }
    }
    trace <- c(trace, new_s1$objective)
    history <- c(utils::tail(history, 20), list(ecm_pack(blocks, new_s1$values)))
    if (!moved && !is.null(jump) && it %% 25 == 0) {
      j <- jump(new_s1, history)
      if (!is.null(j)) {
        new_s0 <- j
        new_s1 <- step(j)
        n_steps <- n_steps + 1L
        trace[length(trace)] <- new_s1$objective
        history <- list()
        moved <- stale(new_s1)
      }
    }
    if ((it %% 5 == 0 || went_down(s1, new_s1)) && degenerate(s1, new_s1)) {
      trace <- trace[-length(trace)]
      break
    }
    done <- is.finite(new_s1$objective) && is.finite(s1$objective) && abs(new_s1$objective - s1$objective) < tol
    s0 <- new_s0
    s1 <- new_s1
    if (moved || halt()) break
    if (done) {
      left <- settle(s1)
      converged <- is.null(left)
      tries <- tries + 1
      if (converged || is.null(left$state) || tries > 20) {
        not_stationary <- left$names
        break
      }
      s0 <- left$state
      s1 <- step(s0)
      n_steps <- n_steps + 1L
      trace <- c(trace, s1$objective)
      history <- list()
      moved <- stale(s1)
      if (moved) break
    }
  }
  # 只走得了一部分、又幾乎沒有變高：就是停住了，看一階條件
  if (moved && !is.null(near) && s1$objective - trace[1] < tol) {
    left <- settle(s1)
    converged <- is.null(left)
    not_stationary <- left$names %||% character()
    moved <- FALSE
  }
  list(state = s1, trace = trace, n_steps = n_steps, n_accepted = n_accepted, converged = converged,
    stale = moved, history = history, not_stationary = not_stationary)
}

# 區塊的值和無界尺度向量之間的轉換（SQUAREM、cond_se、marginal_frame 與 cond_check_ecm 共用）
ecm_pack <- function(blocks, values, ordered_free = FALSE) {
  as.numeric(unlist(lapply(blocks, \(b) block_to_free(b, values[[b$var]], ordered_free = ordered_free)), use.names = FALSE))
}

ecm_unpack <- function(blocks, u, values, ordered_free = FALSE) {
  pos <- 0
  for (b in blocks) {
    if (b$update == "held") next
    n <- block_n_free(b)
    values[[b$var]][] <- block_from_free(b, u[pos + seq_len(n)], ordered_free = ordered_free)
    pos <- pos + n
  }
  values
}

# ---- 設定：積分變數、節點、目標函數包含哪些宣告 ---------------------------------

ecm_setup <- function(cm, plan, prior, n_nodes, adaptive = NULL, analytic = TRUE) {
  no_variational(cm)
  latent <- cm$latent$quadrature
  check_node_names(n_nodes, latent)
  enumerated <- cm$latent$sum
  stoch <- which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1)))
  setup <- list(latent = NULL, params = cm$est_vars, latent_decls = integer(), weighted_decls = integer(),
    discrete = FALSE, shape_cache = new.env(parent = emptyenv()))
  for (v in latent) stop_truncated_latent(cm, v, defining_decl(cm, v)[1])
  # 好幾個變數一起積分（SEM 的 eta1、eta2），或一維常態的先驗依參數而定：聯合積分，通用的適應式格點
  # 好幾個積分變數、enumerate() 與 quadrature() 混用、屬性矩陣（聯合離散區塊）走聯合積分
  joint_vars <- c(latent, enumerated)
  bf <- if (length(latent) == 2 && length(enumerated) == 0) bifactor_shape(cm, plan, latent) else NULL
  if (!is.null(bf)) {
    setup <- bifactor_setup(cm, plan, bf, setup, n_nodes)
    stoch <- setdiff(stoch, bf$priors)
    latent <- character()
  }
  if (length(joint_vars) > 1 && is.null(bf) ||
    any(vapply(enumerated, \(v) plan[[v]]$update == "discrete_joint", logical(1))) ||
    (length(latent) == 1 && (varying_normal_prior(cm, plan[[latent]]) || (isTRUE(adaptive) && moving_grid(cm, plan))))) {
    setup <- joint_latent_setup(cm, plan, joint_vars, setup, n_nodes, adaptive, analytic)
    stoch <- setdiff(stoch, vapply(setup$prior_list, `[[`, integer(1), "decl"))
    latent <- character()
    enumerated <- character()
  }
  if (length(enumerated) == 1) {
    # 列舉積分（|> enumerate()）：節點是離散變數的每個值，節點的先驗權重是它的先驗
    # （依參數而定，每次算目標函數時重算）
    lb <- plan[[enumerated]]
    if (lb$update != "discrete") {
      stop(sprintf("jaba: `%s` is marked enumerate() but is not a categorical or Bernoulli variable", enumerated),
        call. = FALSE)
    }
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", enumerated),
        call. = FALSE)
    }
    ecm_memory_check(cm, length(cm$values[[enumerated]]), length(lb$levels), 1, child_decls(lb))
    setup$latent <- enumerated
    setup$discrete <- TRUE
    setup$prior_varies <- TRUE
    setup$nodes <- matrix(lb$levels)
    setup$latent_prior <- lb$prior_decl
    setup$latent_children <- lb$children
    setup$latent_decls <- vapply(lb$children, `[[`, integer(1), "decl")
    setup$weighted_decls <- c(setup$latent_decls, lb$prior_decl)
    setup$latent_prior_elem <- cm$elem_of_row[[lb$prior_decl]]
    setup$params <- setdiff(cm$est_vars, enumerated)
    stoch <- setdiff(stoch, lb$prior_decl)
  }
  if (length(latent) == 1 && plan[[latent]]$update == "mvnormal") {
    # 多變量常態：先驗平均與共變數要是常數，節點是乘積 Gauss–Hermite 格點 m + A z（A A' = 共變數）
    lb <- plan[[latent]]
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", latent),
        call. = FALSE)
    }
    pr <- mvn_prior(cm, lb$prior_decl, cm$values)
    # 平均與共變數的式子有沒有讀到未固定的估計變數
    prior_args <- jaba.graph::ir_dist_args(cm$ir$decls[[lb$prior_decl]])
    reads_param <- expr_reads_free_est(cm, prior_args)
    constant <- !reads_param && pr$shared && nrow(unique(pr$mean)) == 1
    D <- lb$dim
    if (identical(n_nodes, "stroud7")) {
      # Stroud 7 次球徑求積（lumos_stroud7() 的同一個公式）：3 維 27 點，乘積格點 5^3 = 125 點
      sr <- stroud7(D)
      grid <- sr$nodes
      logw <- log(sr$weights)
      ecm_memory_check(cm, lb$n_units, nrow(grid), D, child_decls(lb))
    } else {
      # 乘積格點建之前先檢查記憶體（n^D 列的格點本身就可能很大）
      setup$kinks <- has_kinks(cm, child_decls(lb), latent)
      nn <- node_counts(n_nodes, stats::setNames(default_nodes(D, kinks = setup$kinks), latent), model_points(cm, latent))
      setup$n_nodes <- nn$n
      setup$n_nodes_user <- nn$user
      setup$n_nodes_base <- nn$base
      n_gh <- nn$n[[1]]
      ecm_memory_check(cm, lb$n_units, n_gh^D, D, child_decls(lb))
      gh <- gauss_hermite(n_gh)
      grid <- as.matrix(expand.grid(rep(list(gh$nodes), D)))
      logw <- rowSums(log(as.matrix(expand.grid(rep(list(gh$weights), D)))))
    }
    # 格點放在起始值的先驗上：中心是平均的平均，A A' 是第一個人的共變數
    m0 <- colMeans(pr$mean)
    cov0 <- solve(pr$prec[[1]])
    A <- t(chol(cov0))
    setup$latent <- latent
    setup$nodes <- sweep(grid %*% t(A), 2, m0, "+")
    setup$log_prior_nodes <- logw
    setup$grid_z <- grid
    setup$cont_cols <- seq_len(D)
    setup$logw <- logw
    setup$latent_prior <- lb$prior_decl
    setup$latent_prior_elem <- seq_len(lb$n_units)
    if (!constant) {
      # 先驗依參數而定（例如 Phi 要估）：格點固定，節點的先驗權重改成目前參數下的多變量常態密度
      # 除以格點的基準密度 N(m0, cov0)。這樣邊際目標仍是同一個積分的數值近似，
      # Phi 的 M 步（節點權重下的二階動差）就是精確的，ECM 保持單調
      setup$prior_varies <- TRUE
      setup$latent_prior <- lb$prior_decl
      setup$latent_prior_elem <- seq_len(lb$n_units)
      P0 <- solve(cov0)
      z <- sweep(setup$nodes, 2, m0)
      log_base <- 0.5 * as.numeric(determinant(P0)$modulus) - D / 2 * log(2 * pi) - 0.5 * rowSums((z %*% P0) * z)
      setup$log_prior_nodes <- logw - log_base
    }
    setup$n_units <- lb$n_units
    setup$unit_elems <- lb$unit_elems
    setup$parts <- stats::setNames(list(list(var = latent, cols = seq_len(D), unit_elems = lb$unit_elems,
      discrete = FALSE, block = lb)), latent)
    setup$prior_list <- list(list(decl = lb$prior_decl, unit = seq_len(lb$n_units)))
    setup$latent_children <- lb$children
    setup$latent_decls <- vapply(lb$children, `[[`, integer(1), "decl")
    setup$weighted_decls <- if (constant) setup$latent_decls else c(setup$latent_decls, lb$prior_decl)
    setup$latent_block <- lb
    setup$params <- setdiff(cm$est_vars, latent)
    stoch <- setdiff(stoch, lb$prior_decl)
  } else if (length(latent) == 1) {
    lb <- plan[[latent]]
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", latent),
        call. = FALSE)
    }
    a <- decl_args(cm, lb$prior_decl, cm$values)
    constant <- constant_normal_prior(cm, lb)
    # 積分只要先驗是常態；條件分配是不是常態（PG 可以抽）不重要，次序反應的 theta 在 Gibbs 是 MH 區塊
    normal_prior <- cm$ir$decls[[lb$prior_decl]]$dist == "dnorm" && !cm$ir$decls[[lb$prior_decl]]$truncated
    if (!normal_prior || !constant) {
      stop(sprintf("jaba: `%s` needs a normal prior with a constant mean and sd for quadrature", latent),
        call. = FALSE)
    }
    if (identical(n_nodes, "stroud7")) stroud7(1)
    setup$kinks <- has_kinks(cm, child_decls(lb), latent)
    nn <- node_counts(n_nodes, stats::setNames(default_nodes(1, kinks = setup$kinks), latent), model_points(cm, latent))
    setup$n_nodes <- nn$n
    setup$n_nodes_user <- nn$user
    setup$n_nodes_base <- nn$base
    ecm_memory_check(cm, length(cm$values[[latent]]), nn$n[[1]], 1, child_decls(lb))
    gh <- gauss_hermite(nn$n[[1]])
    setup$latent <- latent
    setup$nodes <- matrix(a$mean[1] + a$sd[1] * gh$nodes)
    setup$log_prior_nodes <- log(gh$weights)
    setup$z_nodes <- matrix(gh$nodes)
    setup$can_move <- moving_grid(cm, plan)
    setup$cont_cols <- 1L
    setup$latent_children <- lb$children
    setup$latent_decls <- vapply(lb$children, `[[`, integer(1), "decl")
    setup$weighted_decls <- setup$latent_decls
    setup$params <- setdiff(cm$est_vars, latent)
    stoch <- setdiff(stoch, lb$prior_decl)
  }
  other <- setdiff(stoch, setup$latent_decls)
  if (prior == "ml") {
    targets <- vapply(cm$ir$decls[other], `[[`, character(1), "target")
    other <- other[!targets %in% cm$est_vars]
  }
  setup$other_decls <- other
  check_unit_rows(cm, setup)
  check_jumps(cm, setup$weighted_decls, setup$latent)
  setup$use_prior <- prior == "map"
  setup$active_decls <- union(setup$weighted_decls, setup$other_decls)
  setup$has_discrete <- isTRUE(setup$discrete) || length(setup$disc_cols) > 0
  elim_kind <- if (!is.null(setup$bifactor)) {
    "bifactor"
  } else if (isTRUE(setup$joint)) {
    cm$graph_plan$elim_tree$kind %||% "product"
  } else if (isTRUE(setup$discrete)) {
    "discrete_1d"
  } else if (!is.null(setup$latent) && identical(plan[[setup$latent]]$update, "mvnormal")) {
    "mvnormal"
  } else if (!is.null(setup$latent)) {
    "independent_1d"
  } else {
    "none"
  }
  setup$contract <- list(
    elim_kind = elim_kind,
    prior = prior,
    has_discrete = setup$has_discrete,
    active_decls = sort(setup$active_decls),
    nz_pattern = cm$graph_plan$nz_pattern
  )
  discrete_params <- Filter(\(v) plan[[v]]$update %in% c("discrete", "discrete_joint"), setup$params)
  if (length(discrete_params) > 0) {
    stop(sprintf("jaba: ECM needs the discrete variable `%s` integrated out with |> enumerate()", discrete_params[1]),
      call. = FALSE)
  }
  laplace_setup(cm, plan, setup)
}

# 積分是一個單位（人）接一個單位做的，所以子宣告的每一列要剛好讀一個單位。讀到兩個以上時（theta[p1] - theta[p2]、
# theta[1:N]、兩個人的類別），概似不能拆成單位的乘積，這些列會被漏掉：在計算之前就停
check_unit_rows <- function(cm, setup) {
  for (ch in setup$latent_children) {
    bad <- which(is.na(ch$elem))
    if (length(bad) == 0) next
    d <- cm$ir$decls[[ch$decl]]
    vars <- intersect(setup$latent, all.vars(d$rhs))
    v <- vars[vapply(vars, \(w) anyDuplicated(var_reads(cm, w)$row[cm$ir$row_decl[var_reads(cm, w)$row] == ch$decl]) > 0, logical(1))][1]
    if (is.na(v)) v <- vars[1]
    # 整個變數寫成 theta[1:N]：多半是想要每一列讀自己的那個元素
    whole <- all(vapply(index_calls(d$rhs, v), \(e) length(e) == 3 && !any(all.vars(e[[3]]) %in% d$index_names), logical(1)))
    stop(sprintf("jaba: %d of %d rows of `%s` read more than one element of `%s`, which is integrated one element at a time. ",
      length(bad), d$n_rows, d$target, v),
      if (!whole && length(dim(cm$values[[v]])) == 2) sprintf(paste0("If the rows of `%s` are persons, write each column as ",
        "its own variable, like %s1 ~ normal(0, 1, dim = N) |> quadrature(), or the whole row with multi_normal(). "), v, v),
      if (whole) sprintf("If every row has its own element, write `%s` without the index, or `%s[id]` with a data vector `id`. ", v, v),
      sprintf("If a row depends on several elements (like %s[p1] - %s[p2]), use cond_gibbs() or the package jaba.torch", v, v),
      call. = FALSE)
  }
  invisible()
}

# 只保留目標函數裡實際出現的子宣告（例如 prior = "ml" 時拿掉超先驗的子宣告，使 E 步與 CM 步目標完全一致）
ecm_filter_block <- function(b, setup) {
  if (is.null(setup$active_decls)) return(b)
  b$children <- Filter(\(ch) ch$decl %in% setup$active_decls, b$children)
  b$mvn_children <- Filter(\(ch) ch$decl %in% setup$active_decls, b$mvn_children)
  b
}

# 區塊子宣告的編號
child_decls <- function(lb) vapply(lb$children, `[[`, integer(1), "decl")

# 標準多變量常態的 Stroud 7 次求積（3 到 6 維），移植自 lumos::lumos_stroud7()
stroud7 <- function(d) {
  d <- as.integer(d)
  if (is.na(d) || !(d %in% 3:6)) {
    stop("jaba: n_nodes = \"stroud7\" needs a 3- to 6-dimensional quadrature variable", call. = FALSE)
  }
  parts <- function(tt) c(1 - (d - 1) * (tt - 1)^2 / (2 * tt^2) - 1 / tt^2, 3 - (d - 1) * (tt - 1) / tt - 1 / tt, 16 - 2 * d)
  f <- function(tt) {
    p <- parts(tt)
    p[2]^2 - p[1] * p[3]
  }
  grid <- seq(1.0001, 50, length.out = 5000)
  fv <- vapply(grid, f, numeric(1))
  i <- which(diff(sign(fv)) != 0)[1]
  tt <- stats::uniroot(f, grid[c(i, i + 1)], tol = 1e-15)$root
  p <- parts(tt)
  rr <- p[3] / p[2]
  ss <- 2 * tt / (tt - 1)
  w1 <- p[1] / rr / 2
  w2 <- 1 / (2 * ss^3)
  w3 <- 1 / tt^3 / 2^d
  w0 <- 1 - 2 * d * w1 - 2 * d * (d - 1) * w2 - 2^d * w3
  ax <- do.call(rbind, lapply(seq_len(d), \(ii) {
    e <- matrix(0, 2, d)
    e[, ii] <- c(-1, 1) * sqrt(rr)
    e
  }))
  pr <- do.call(rbind, lapply(utils::combn(d, 2, simplify = FALSE), \(ij) {
    e <- matrix(0, 4, d)
    e[, ij] <- as.matrix(expand.grid(c(-1, 1), c(-1, 1))) * sqrt(ss)
    e
  }))
  cube <- as.matrix(expand.grid(rep(list(c(-1, 1)), d))) * sqrt(tt)
  list(nodes = unname(rbind(numeric(d), ax, pr, unname(cube))),
    weights = c(w0, rep(w1, nrow(ax)), rep(w2, nrow(pr)), rep(w3, nrow(cube))))
}

# 標準常態的 Gauss–Hermite 節點與權重（Golub–Welsch：Hermite 多項式的 Jacobi 矩陣）
# 一維常態先驗的平均與標準差是不是常數（擾動其他變數後也不變）
# 一維常態先驗的平均或標準差隨人或參數而變（多群組、潛在迴歸）。條件分配不必是常態：
# 多類別題的 theta 在 Gibbs 是 MH 區塊，積分時走同一條路
varying_normal_prior <- function(cm, lb) {
  d <- cm$ir$decls[[lb$prior_decl]]
  lb$update %in% c("normal", "mh") && d$dist == "dnorm" && !d$truncated && !constant_normal_prior(cm, lb)
}

# 先驗是常數的一維常態，而且概似沒有折點：格點可以跟著每個人走
default_adaptive <- function(cm, plan, n_nodes, custom) {
  if (length(custom) == 0 && !identical(n_nodes, "stroud7") && moving_grid(cm, plan)) TRUE
}

moving_grid <- function(cm, plan) {
  if (length(cm$latent$quadrature) != 1 || length(cm$latent$sum) > 0) return(FALSE)
  lb <- plan[[cm$latent$quadrature]]
  lb$update %in% c("normal", "mh") && length(lb$mvn_children) == 0 && !has_kinks(cm, child_decls(lb), lb$var) && constant_normal_prior(cm, lb)
}

constant_normal_prior <- function(cm, lb) {
  d <- cm$ir$decls[[lb$prior_decl]]
  if (d$dist != "dnorm" || isTRUE(d$truncated)) return(FALSE)
  da <- jaba.graph::ir_dist_args(d)
  if (expr_reads_free_est(cm, da)) return(FALSE)
  a <- decl_args(cm, lb$prior_decl, cm$values)
  length(unique(a$mean)) == 1L && length(unique(a$sd)) == 1L
}

# ---- 聯合積分：同一組單位（人）上的好幾個變數 ----------------------------------------

# 每個積分變數的元素對到單位：一維常態的第 i 個元素是第 i 個人，多變量常態用區塊的 unit_elems。
# 每個讀到積分變數的宣告，每一列對到一個人（讀好幾個積分變數時要是同一個人）。
# 先驗宣告（含讀到其他積分變數的，例如 eta2 ~ normal(beta * eta1, ...)）放進 prior_list，
# 每個節點的先驗權重是它們的對數密度總和，隨參數變動
joint_latent_setup <- function(cm, plan, latent, setup, n_nodes, adaptive = NULL, analytic = TRUE) {
  parts <- list()
  col <- 0
  n_units <- NULL
  unit_of <- list()
  discrete_vars <- cm$latent$sum
  for (v in latent) {
    lb <- plan[[v]]
    is_disc <- v %in% discrete_vars
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", v),
        call. = FALSE)
    }
    if (is_disc && !lb$update %in% c("discrete", "discrete_joint")) {
      stop(sprintf("jaba: `%s` is marked enumerate() but is not a categorical or Bernoulli variable", v),
        call. = FALSE)
    }
    normal_prior <- cm$ir$decls[[lb$prior_decl]]$dist %in% c("dnorm", "dmnorm") && !cm$ir$decls[[lb$prior_decl]]$truncated
    if (!is_disc && !(lb$update %in% c("normal", "mvnormal") || (lb$update == "mh" && normal_prior))) {
      stop(sprintf("jaba: `%s` is marked quadrature() but is not a normal or multi_normal variable. Use cond_gibbs() for this model", v),
        call. = FALSE)
    }
    if (lb$update == "normal" && cm$ir$decls[[lb$prior_decl]]$truncated) {
      stop(sprintf("jaba: quadrature() needs an untruncated prior for `%s`", v), call. = FALSE)
    }
    ue <- if (lb$update %in% c("mvnormal", "discrete_joint")) lb$unit_elems else matrix(seq_len(lb$n_elem))
    if (!is.null(n_units) && nrow(ue) != n_units) {
      stop_unit_mismatch(cm, names(unit_of)[length(unit_of)], n_units, v, nrow(ue))
    }
    n_units <- nrow(ue)
    u <- integer(length(cm$values[[v]]))
    u[as.vector(ue)] <- rep(seq_len(n_units), ncol(ue))
    unit_of[[v]] <- u
    parts[[v]] <- list(var = v, cols = col + seq_len(ncol(ue)), unit_elems = ue, discrete = is_disc,
      levels = lb$levels, block = lb)
    col <- col + ncol(ue)
  }
  # 每個宣告每一列的人
  row_unit <- list()
  put <- function(k, units) {
    key <- as.character(k)
    old <- row_unit[[key]] %||% rep(NA_integer_, cm$ir$decls[[k]]$n_rows)
    clash <- !is.na(old) & !is.na(units) & old != units
    if (any(clash)) {
      stop(sprintf("jaba: a row of `%s` reads different persons of the integrated variables", cm$ir$decls[[k]]$target),
        call. = FALSE)
    }
    old[is.na(old)] <- units[is.na(old)]
    row_unit[[key]] <<- old
  }
  priors <- integer()
  for (v in latent) {
    lb <- plan[[v]]
    priors <- c(priors, lb$prior_decl)
    put(lb$prior_decl, if (lb$update == "mvnormal") seq_len(n_units) else unit_of[[v]][cm$elem_of_row[[lb$prior_decl]]])
    for (ch in lb$children) {
      if (isTRUE(ch$dynamic)) stop("jaba: integrated variables cannot be read through a class index", call. = FALSE)
      e <- if (lb$update %in% c("mvnormal", "discrete_joint")) ch$unit else unit_of[[v]][ch$elem]
      put(ch$decl, e)
    }
  }
  kids <- setdiff(as.integer(names(row_unit)), priors)
  D <- col
  disc_cols <- unlist(lapply(Filter(\(p) p$discrete, parts), `[[`, "cols"))
  cont_cols <- setdiff(seq_len(D), disc_cols)
  if (identical(n_nodes, "stroud7")) {
    stop("jaba: n_nodes = \"stroud7\" is available for one multi_normal() |> quadrature() variable", call. = FALSE)
  }
  if (length(cont_cols) > 0) {
    setup$kinks <- has_kinks(cm, c(kids, priors), names(Filter(\(p) !p$discrete, parts)))
    moves <- !isFALSE(adaptive) && length(disc_cols) == 0 && !setup$kinks
    # 給定其他積分變數是常態的變數（速度）排在最後：格點跟著每個人走時 3 個節點就精確
    exact <- if (moves && analytic) normal_given_rest(cm, parts, c(kids, priors)) else character()
    vars <- names(Filter(\(p) !p$discrete, parts))
    if (length(exact) == length(vars)) exact <- exact[-1]
    k <- length(cont_cols) - length(exact)
    default <- stats::setNames(ifelse(vars %in% exact, 3L, default_nodes(k, moves, setup$kinks)), vars)
    nn <- node_counts(n_nodes, default, model_points(cm, vars))
    setup$n_nodes <- nn$n
    setup$n_nodes_user <- nn$user
    setup$n_nodes_base <- nn$base
    setup$exact_vars <- exact
    setup$grid_order <- order(unlist(lapply(parts, \(p) rep(p$var %in% exact, length(p$cols)))))
    gh <- lapply(nn$n, gauss_hermite)
  }
  setup$joint <- TRUE
  setup$latent <- latent
  setup$parts <- parts
  setup$n_units <- n_units
  setup$row_unit <- row_unit
  setup$prior_list <- lapply(priors, \(k) list(decl = k, unit = row_unit[[as.character(k)]]))
  setup$latent_children <- lapply(kids, \(k) list(decl = k, elem = row_unit[[as.character(k)]]))
  setup$latent_decls <- kids
  setup$weighted_decls <- c(kids, priors)
  # 格點：連續的維度是標準 Gauss–Hermite z，離散的維度是各個值。連續部分的權重是 GH 權重
  axes <- vector("list", D)
  wax <- vector("list", D)
  for (p in parts) for (j in seq_along(p$cols)) {
    axes[[p$cols[j]]] <- if (p$discrete) p$levels else gh[[p$var]]$nodes
    wax[[p$cols[j]]] <- if (p$discrete) rep(1, length(p$levels)) else gh[[p$var]]$weights
  }
  # 乘積格點建之前先檢查記憶體
  ecm_memory_check(cm, n_units, prod(as.numeric(lengths(axes))), D, kids)
  setup$grid_z <- as.matrix(expand.grid(axes))
  setup$logw <- rowSums(log(as.matrix(expand.grid(wax))))
  setup$nodes <- setup$grid_z
  setup$disc_cols <- disc_cols
  setup$cont_cols <- cont_cols
  setup$prior_varies <- TRUE
  setup$prior_known <- length(latent) == 1 && constant_normal_prior(cm, plan[[latent]])
  setup$params <- setdiff(cm$est_vars, latent)
  fixed_joint_nodes(cm, setup)
}

# 不做適應時的固定節點：連續部分放在起始值的先驗上（一維常態：平均與標準差的平均，
# 多變量常態：第一個人的平均與共變數），節點先驗權重 = GH 權重 − 基準密度（先驗宣告另外加）
fixed_joint_nodes <- function(cm, setup) {
  X <- setup$grid_z
  log_base <- numeric(nrow(X))
  for (p in setup$parts) {
    if (p$discrete) next
    lb <- p$block
    Z <- X[, p$cols, drop = FALSE]
    if (lb$update == "mvnormal") {
      pr <- mvn_prior(cm, lb$prior_decl, cm$values)
      m0 <- pr$mean[1, ]
      A <- inverse_root(pr$prec[[1]])
    } else {
      a <- decl_args(cm, lb$prior_decl, cm$values)
      m0 <- mean(a$mean)
      A <- matrix(mean(a$sd))
    }
    X[, p$cols] <- sweep(Z %*% t(A), 2, m0, "+")
    log_base <- log_base - sum(log(diag(A))) - ncol(Z) / 2 * log(2 * pi) - 0.5 * rowSums(Z^2)
  }
  n <- setup$n_units
  setup$node_array <- array(rep(X, each = n), c(n, nrow(X), ncol(X)))
  setup$log_prior_nodes <- setup$logw - log_base
  setup
}

# 每個人的對數聯合密度（子宣告加先驗宣告，依人加總）
unit_logjoint <- function(cm, setup, values) {
  n <- setup$n_units
  out <- numeric(n)
  for (ch in c(setup$latent_children, lapply(setup$prior_list, \(p) list(decl = p$decl, elem = p$unit)))) {
    rows <- !is.na(ch$elem)
    out <- out + sum_by(freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, values))[rows], ch$elem[rows], n)
  }
  out
}

# 聯合積分變數的值（人 × 維度）
get_joint <- function(setup, values) {
  X <- matrix(0, setup$n_units, length(unlist(lapply(setup$parts, `[[`, "cols"))))
  for (p in setup$parts) X[, p$cols] <- matrix(values[[p$var]][as.vector(p$unit_elems)], setup$n_units)
  X
}

set_joint <- function(setup, values, X) {
  if (!is.null(setup$scatter)) {
    # 合併過（R/collapse.R）：留下的列可能來自同一類裡不同的人，這些人都要有這一類的值
    values[[setup$latent]][setup$scatter$elem] <- X[setup$scatter$unit, 1]
    return(values)
  }
  for (p in setup$parts) values[[p$var]][as.vector(p$unit_elems)] <- as.vector(X[, p$cols, drop = FALSE])
  values
}

# 每個維度的先驗標準差（給定其他維度；各單位取最大的）
latent_prior_sd <- function(cm, setup, values) {
  out <- numeric(ncol(setup$grid_z))
  for (p in setup$parts) {
    k <- p$block$prior_decl
    out[p$cols] <- if (p$discrete) 1 else if (p$block$update == "mvnormal") {
      do.call(pmax, lapply(mvn_prior(cm, k, values)$prec, \(P) 1 / sqrt(diag(P))))
    } else max(decl_args(cm, k, values)$sd)
  }
  out[!is.finite(out) | out <= 0] <- 1
  out
}

# 通用的適應式積分：每個人的條件眾數用數值牛頓法（梯度與 Hessian 用中央差分，所有人一起算），
# 曲率取眾數的負 Hessian。和 adapt_setup() 一樣把格點放成 mu_i + A_i z。
# 整個計算在 X / S 上做，S 是每個人、每個維度的條件標準差（從先驗的標準差開始，之後由曲率更新）：
# 差分的步長、曲率的下限、停止的門檻都是相對於 S，所以和資料的單位無關
# target：換掉每個人的目標（X 是人 × 維度），測試用來和數值的作法比
adapt_setup_numeric <- function(cm, setup, values, max_newton = 50, h = 1e-3, target = NULL) {
  X <- get_joint(setup, values)
  n <- nrow(X)
  D <- ncol(X)
  fast <- if (is.null(target)) place_concave(cm, setup, values, X)
  if (!is.null(fast)) return(placed_setup(cm, setup, values, fast$nodes, fast$log_base))
  S0 <- S <- matrix(rep(latent_prior_sd(cm, setup, values), each = n), n)
  f <- target %||% function(X) unit_logjoint(cm, setup, set_joint(setup, values, X))
  derivs <- function(X) {
    f0 <- f(X)
    g <- matrix(0, n, D)
    H <- array(0, c(n, D, D))
    fp <- fm <- matrix(0, n, D)
    for (j in seq_len(D)) {
      E <- matrix(0, n, D)
      E[, j] <- h * S[, j]
      fp[, j] <- f(X + E)
      fm[, j] <- f(X - E)
      g[, j] <- (fp[, j] - fm[, j]) / (2 * h)
      H[, j, j] <- (fp[, j] - 2 * f0 + fm[, j]) / h^2
    }
    for (j in seq_len(D)) for (k in seq_len(D)) {
      if (k <= j) next
      E <- F <- matrix(0, n, D)
      E[, j] <- F[, j] <- h * S[, j]
      E[, k] <- h * S[, k]
      F[, k] <- -E[, k]
      H[, j, k] <- H[, k, j] <- (f(X + E) - f(X + F) - f(X - F) + f(X - E)) / (4 * h^2)
    }
    list(f = f0, g = g, H = H)
  }
  # 負 Hessian 的反矩陣。用特徵值算，尺度差很多時（標準差快到 0）也算得出來
  inv_neg_hess <- function(H, i) {
    M <- -matrix(H[i, , ], D)
    M <- (M + t(M)) / 2
    ev <- eigen(M, symmetric = TRUE)
    ev$vectors %*% (t(ev$vectors) / pmax(ev$values, 1e-6))
  }
  for (it in seq_len(max_newton)) {
    d <- derivs(X)
    curv <- vapply(seq_len(D), \(j) -d$H[, j, j], numeric(n))
    # 步長太大，走到密度是 0 的地方：縮小再算
    d$g[!is.finite(d$g)] <- 0
    d$H[!is.finite(d$H)] <- 0
    step <- if (D == 1) {
      matrix(d$g[, 1] / pmax(-d$H[, 1, 1], 1e-6), n)
    } else {
      matrix(t(vapply(seq_len(n), \(i) inv_neg_hess(d$H, i) %*% d$g[i, ], numeric(D))), n)
    }
    # 每個人各自做步長減半，只接受不下降的步
    todo <- rep(TRUE, n)
    for (halving in 1:30) {
      Xn <- X
      Xn[todo, ] <- X[todo, ] + step[todo, ] * S[todo, ]
      fn <- f(Xn)
      ok <- todo & is.finite(fn) & fn >= d$f - 1e-12
      X[ok, ] <- Xn[ok, ]
      todo <- todo & !ok
      if (!any(todo)) break
      step[todo, ] <- step[todo, ] / 2
    }
    old <- S
    S[] <- ifelse(is.finite(curv), pmin(S0, S / sqrt(pmax(curv, 1e-6))), S / 30)
    if (max(abs(step)) < 1e-8 && max(abs(log(S / old))) < 1) break
  }
  # 差分走到密度是 0 的地方（兩個向度的相關快到 1）：那個人的步長縮小再算
  for (try in 1:8) {
    d <- derivs(X)
    bad <- rowSums(!is.finite(d$H)) > 0
    if (!any(bad)) break
    S[bad, ] <- S[bad, ] / 10
  }
  d$H[!is.finite(d$H)] <- 0
  Z <- setup$grid_z
  Q <- nrow(Z)
  o <- setup$grid_order %||% seq_len(D)
  arr <- array(0, c(n, Q, D))
  log_base <- matrix(0, n, Q)
  if (D == 1) {
    # 一維：每個人的尺度就是曲率的平方根倒數，不用逐人分解矩陣
    # 概似不是對數凹的時候（猜測參數）眾數的曲率可能太小，尺度最多是先驗標準差的兩倍
    scale <- pmin(S[, 1] / sqrt(pmax(-d$H[, 1, 1], 1e-6)), scale_cap(cm, setup, values))
    arr[, , 1] <- X[, 1] + outer(scale, Z[, 1])
    log_base[] <- outer(-log(scale) - 0.5 * log(2 * pi), 0.5 * Z[, 1]^2, "-")
  } else for (i in seq_len(n)) {
    # o 是維度的順序：排在後面的維度在給定前面的維度時的條件分配上放節點
    # 先在 S 的尺度上分解再乘回去：標準差小到 1e-160 時，平方在浮點數裡就是 0
    A <- matrix(0, D, D)
    A[o, o] <- S[i, o] * lower_root(inv_neg_hess(d$H, i)[o, o])
    arr[i, , ] <- sweep(Z %*% t(A), 2, X[i, ], "+")
    log_base[i, ] <- -sum(log(diag(A))) - D / 2 * log(2 * pi) - 0.5 * rowSums(Z^2)
  }
  # 標準差小到浮點數的精度不夠（1e-308 以下）：密度只剩捨入誤差，目標函數當成 -Inf，和標準差是 0 時一樣
  if (any(S0 < .Machine$double.xmin)) log_base[] <- Inf
  placed_setup(cm, setup, values, arr, log_base)
}

# 節點與基準密度放進 setup
placed_setup <- function(cm, setup, values, arr, log_base) {
  setup$node_array <- arr
  setup$log_prior_nodes <- rep(setup$logw, each = nrow(log_base)) - log_base
  # 先驗是常數時，節點上的先驗密度先算好，每次 E 步不必重算
  setup$prior_varies <- !isTRUE(setup$prior_known)
  if (isTRUE(setup$prior_known)) {
    a <- decl_args(cm, setup$prior_list[[1]]$decl, values)
    setup$log_prior_nodes <- setup$log_prior_nodes + stats::dnorm(arr[, , 1], a$mean[1], a$sd[1], log = TRUE)
  }
  if (!is.null(setup$prior_list)) {
    setup$weighted_decls <- unique(c(setup$weighted_decls, vapply(setup$prior_list, `[[`, integer(1), "decl")))
    setup$active_decls <- c(union(setup$weighted_decls, setup$other_decls), setup$laplace$priors)
  }
  setup
}

# V 的 Cholesky 因子（下三角）。積分變數的標準差快到 0 時 V 幾乎退化，補到剛好可以分解；
# 這種擬合由 zero_scales()、sunk_scales() 停下來
lower_root <- function(V) {
  A <- tryCatch(t(chol(V)), error = function(e) NULL)
  if (!is.null(A)) return(A)
  s <- sqrt(pmax(diag(V), .Machine$double.xmin))
  C <- V / outer(s, s)
  C[!is.finite(C)] <- 0
  for (add in 10^(-14:0)) {
    A <- tryCatch(t(chol(C + diag(add, nrow(C)))), error = function(e) NULL)
    if (!is.null(A)) return(s * A)
  }
  diag(s)
}

# 一維適應式格點的尺度上限：先驗標準差的兩倍，每個單位一個值
scale_cap <- function(cm, setup, values) {
  p <- setup$prior_list[[1]]
  sd <- rep_len(decl_args(cm, p$decl, values)$sd, length(p$unit))
  out <- rep(Inf, setup$n_units)
  out[p$unit] <- ifelse(is.finite(sd) & sd > 0, 2 * sd, Inf)
  out
}

gauss_hermite <- function(n) {
  if (n < 2) return(list(nodes = 0, weights = 1))
  off <- sqrt(seq_len(n - 1))
  jacobi <- matrix(0, n, n)
  jacobi[cbind(1:(n - 1), 2:n)] <- off
  jacobi[cbind(2:n, 1:(n - 1))] <- off
  x <- sort(eigen(jacobi, symmetric = TRUE, only.values = TRUE)$values)
  x <- (x - rev(x)) / 2
  # 權重 1 / sum p_k(x)^2（p_k 是標準化的 Hermite 多項式）。取特徵向量的平方時，尾端的權重（1e-40 以下）只剩捨入誤差
  # 節點多時尾端的 p_k 超過浮點數的上限：太大就縮小，縮了多少記在 shift（對數）
  p0 <- shift <- numeric(n)
  p1 <- total <- rep(1, n)
  for (k in seq_len(n - 1)) {
    p2 <- (x * p1 - sqrt(k - 1) * p0) / sqrt(k)
    p0 <- p1
    p1 <- p2
    total <- total + p1^2
    big <- total > 1e200
    if (any(big)) {
      p0[big] <- p0[big] * 1e-100
      p1[big] <- p1[big] * 1e-100
      total[big] <- total[big] * 1e-200
      shift[big] <- shift[big] + 200 * log(10)
    }
  }
  w <- exp(-log(total) - shift)
  list(nodes = x, weights = w / sum(w))
}

# 每個人在每個節點的對數概似（積分變數各元素 × 節點）
node_loglik <- function(cm, setup, values) {
  n <- latent_n(setup, values)
  if (affine_available(setup)) {
    # 仿射快速路徑（R/affine.R），不適用的子宣告逐一退回整欄求值或逐節點迴圈
    out <- matrix(0, n, nrow(setup$nodes))
    for (ch in setup$latent_children) {
      ll <- affine_loglik(cm, setup, ch$decl, values, ch$elem)
      if (is.null(ll)) ll <- child_loglik_nodes(cm, setup, ch, values, n)
      out <- out + ll
    }
    return(out)
  }
  if (!is.null(stacked_of(setup))) {
    out <- matrix(0, n, nrow(setup$nodes))
    for (ch in setup$latent_children) {
      ll <- decl_loglik_nodes(cm, setup, ch$decl, values, stacked_of(setup))
      if (is.null(ll)) {
        out <- NULL
        break
      }
      rows <- !is.na(ch$elem)
      out <- out + sum_by_nodes(freq_rows(setup, ch$decl, ll)[rows, , drop = FALSE], ch$elem[rows], n)
    }
    if (!is.null(out)) return(out)
  }
  out <- matrix(0, n, nrow(setup$nodes))
  for (q in seq_len(nrow(setup$nodes))) {
    values <- set_node(setup, values, q)
    for (ch in setup$latent_children) {
      rows <- !is.na(ch$elem)
      ll <- freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, values))[rows]
      out[, q] <- out[, q] + sum_by(ll, ch$elem[rows], n)
    }
  }
  out
}

# 一個子宣告的單位 × 節點對數概似（整欄求值，不行時逐節點）
child_loglik_nodes <- function(cm, setup, ch, values, n) {
  rows <- !is.na(ch$elem)
  if (!is.null(stacked_of(setup))) {
    ll <- decl_loglik_nodes(cm, setup, ch$decl, values, stacked_of(setup))
    if (!is.null(ll)) return(sum_by_nodes(freq_rows(setup, ch$decl, ll)[rows, , drop = FALSE], ch$elem[rows], n))
  }
  out <- matrix(0, n, nrow(setup$nodes))
  for (q in seq_len(nrow(setup$nodes))) {
    vq <- set_node(setup, values, q)
    out[, q] <- sum_by(freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, vq))[rows], ch$elem[rows], n)
  }
  out
}

# 積分變數設成第 q 個節點（每個元素或每個單位都設成同一個節點）。setup$nodes 是節點 × 維度
set_node <- function(setup, values, q) {
  if (isTRUE(setup$joint)) return(set_joint(setup, values, matrix(setup$node_array[, q, ], setup$n_units)))
  if (!is.null(setup$scatter)) {
    values[[setup$latent]][setup$scatter$elem] <- setup$nodes[q, 1]
  } else if (!is.null(setup$node_array)) {
    values[[setup$latent]][as.vector(setup$unit_elems)] <- as.vector(setup$node_array[, q, ])
  } else if (is.null(setup$unit_elems)) {
    values[[setup$latent]][] <- setup$nodes[q, 1]
  } else {
    values[[setup$latent]][as.vector(setup$unit_elems)] <- rep(setup$nodes[q, ], each = setup$n_units)
  }
  values
}

# 每個人在每個節點的積分變數值（人 × 節點 × 維度）
node_values <- function(setup, n) {
  if (!is.null(setup$node_array)) return(setup$node_array)
  array(rep(setup$nodes, each = n), c(n, nrow(setup$nodes), ncol(setup$nodes)))
}

# 適應式積分（Pinheiro 與 Bates 1995 的作法）：每個人的格點改成 mu_i + A_i z，
# mu_i 是目前參數下積分變數的條件眾數，A_i A_i' 是那裡負 Hessian 的反矩陣。
# 眾數用多變量常態區塊的條件分配迭代（logit 用 Pólya–Gamma 期望，是單調的 MM 步），
# 曲率用真正的 Hessian（logit：size p (1 - p)）。節點的先驗權重改成先驗密度除以 N(mu_i, S_i)
adapt_setup <- function(cm, setup, values, max_newton = 100) {
  lb <- setup$latent_block
  U <- lb$unit_elems
  D <- lb$dim
  n <- lb$n_units
  decl_names <- vapply(lb$children, \(ch) as.character(ch$decl), "")
  solve_units <- function(part) t(vapply(seq_len(n), \(i) {
    Q <- part$Q[, , i]
    tryCatch(solve(Q, part$num[i, ]), error = \(e) drop(tcrossprod(inverse_root(Q)) %*% part$num[i, ]))
  }, numeric(D)))
  for (it in seq_len(max_newton)) {
    aug <- stats::setNames(lapply(lb$children, \(ch) expected_aug(cm, ch$decl, values)), decl_names)
    x <- matrix(solve_units(mvn_conditional(cm, lb, values, aug, with_prior = TRUE)), n)
    change <- max(abs(x - matrix(values[[lb$var]][as.vector(U)], n)))
    values[[lb$var]][as.vector(U)] <- as.vector(x)
    if (change < 1e-8) break
  }
  part_fun <- function(ch) {
    k <- ch$decl
    fam <- cm$families[[k]]
    if (fam$type == "logit") {
      p <- stats::plogis(eval_decl(cm, k, fam$eta, values))
      return(child_mvn_part(cm, lb, ch, values, eval_decl(cm, k, fam$size, values) * p * (1 - p)))
    }
    if (fam$type == "probit") {
      y <- decl_target(cm, k, values)
      eta <- eval_decl(cm, k, fam$eta, values)
      s <- ifelse(y > 0.5, 1, -1)
      r <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(s * eta, log.p = TRUE))
      w <- ifelse(s * eta < -20, 1 / (eta^2 + 1), pmin(pmax(r * (r + s * eta), 0), 1))
      return(child_mvn_part(cm, lb, ch, values, numeric(), weight = w))
    }
    child_mvn_part(cm, lb, ch, values, NULL)
  }
  part <- mvn_conditional(cm, lb, values, NULL, with_prior = TRUE, part_fun = part_fun)
  Z <- setup$grid_z
  Q <- nrow(Z)
  arr <- array(0, c(n, Q, D))
  log_base <- matrix(0, n, Q)
  for (i in seq_len(n)) {
    A <- inverse_root(part$Q[, , i])
    arr[i, , ] <- sweep(Z %*% t(A), 2, x[i, ], "+")
    # N(mu_i, S_i) 在 mu_i + A z 的對數密度：-log|A| - D/2 log(2 pi) - z'z / 2
    log_base[i, ] <- -sum(log(diag(A))) - D / 2 * log(2 * pi) - 0.5 * rowSums(Z^2)
  }
  setup$node_array <- arr
  setup$log_prior_nodes <- sweep(-log_base, 2, setup$logw, "+")
  setup$prior_varies <- TRUE
  setup
}

# 積分變數每個單位的事後平均（單位 × 維度）
latent_posterior_mean <- function(setup, weights) {
  eta <- node_values(setup, nrow(weights))
  matrix(vapply(seq_len(dim(eta)[3]), \(j) rowSums(weights * eta[, , j]), numeric(nrow(weights))), nrow(weights))
}

latent_n <- function(setup, values) setup$n_units %||% length(values[[setup$latent]])

# 離散積分變數每個元素在每個值的對數先驗（元素 × 值）
latent_log_prior <- function(cm, setup, values) {
  if (isTRUE(setup$joint)) {
    if (affine_available(setup)) {
      out <- matrix(0, setup$n_units, nrow(setup$grid_z))
      for (p in setup$prior_list) {
        ll <- affine_loglik(cm, setup, p$decl, values, p$unit)
        if (is.null(ll)) {
          out <- NULL
          break
        }
        out <- out + ll
      }
      if (!is.null(out)) return(out)
    }
    if (!is.null(stacked_of(setup))) {
      out <- matrix(0, setup$n_units, nrow(setup$grid_z))
      for (p in setup$prior_list) {
        ll <- decl_loglik_nodes(cm, setup, p$decl, values, stacked_of(setup))
        if (is.null(ll)) {
          out <- NULL
          break
        }
        rows <- !is.na(p$unit)
        out <- out + sum_by_nodes(ll[rows, , drop = FALSE], p$unit[rows], setup$n_units)
      }
      if (!is.null(out)) return(out)
    }
    out <- matrix(0, setup$n_units, nrow(setup$grid_z))
    for (q in seq_len(ncol(out))) {
      vq <- set_node(setup, values, q)
      for (p in setup$prior_list) {
        rows <- !is.na(p$unit)
        out[, q] <- out[, q] + sum_by(decl_loglik(cm, p$decl, vq)[rows], p$unit[rows], setup$n_units)
      }
    }
    return(out)
  }
  k <- setup$latent_prior
  e <- setup$latent_prior_elem
  out <- matrix(0, latent_n(setup, values), nrow(setup$nodes))
  for (q in seq_len(nrow(setup$nodes))) {
    values <- set_node(setup, values, q)
    out[e, q] <- decl_loglik(cm, k, values)
  }
  out
}

# 邊際目標函數與節點權重
ecm_objective <- function(cm, setup, values) {
  if (!is.null(setup$laplace)) return(laplace_objective(cm, setup, values))
  other <- sum(vapply(setup$other_decls, \(k) sum(decl_loglik(cm, k, values)), numeric(1)))
  # ordered()：不遞增的切點在參數空間外
  for (v in names(cm$ordered)) {
    other <- other + sum(order_penalty(cm, list(var = v, n_elem = length(values[[v]])), values[[v]]))
  }
  if (is.null(setup$latent)) return(list(value = other, weights = NULL))
  joint <- node_loglik(cm, setup, values)
  if (!is.null(setup$bifactor)) return(bifactor_reduce(setup, joint, other))
  if (isTRUE(setup$prior_varies)) joint <- joint + latent_log_prior(cm, setup, values)
  if (is.matrix(setup$log_prior_nodes)) {
    joint <- joint + setup$log_prior_nodes
  } else if (!is.null(setup$log_prior_nodes)) {
    joint <- joint + rep(setup$log_prior_nodes, each = nrow(joint))
  }
  post <- .node_posterior(joint, TRUE)
  log_marginal <- post$log_marginal
  weights <- post$weights
  # 反應組型壓縮（R/collapse.R）：每列是一個組型，乘上人數。
  # CM 步的加總都是「列的量 × 節點權重」，權重乘上人數就等於對每個人加總
  if (!is.null(setup$freq)) return(list(value = sum(setup$freq * log_marginal) + other, weights = weights * setup$freq))
  list(value = sum(log_marginal) + other, weights = weights)
}

# ---- CM 步：常態區塊 ------------------------------------------------------------

pg_mean <- function(size, eta) {
  out <- size * tanh(eta / 2) / (2 * eta)
  small <- abs(eta) < 1e-6
  if (any(small)) out[small] <- (size / 4 + 0 * eta)[small]
  out
}

probit_latent_mean <- function(y, eta) {
  ratio_pos <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(eta, log.p = TRUE))
  ratio_neg <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(-eta, log.p = TRUE))
  ifelse(y > 0.5, eta + ratio_pos, eta - ratio_neg)
}

# 擴充變數在目前值的期望值（logit：PG 平均，probit：截斷常態平均）
expected_aug <- function(cm, k, values) {
  fam <- cm$families[[k]]
  eta <- eval_decl(cm, k, fam$eta, values)
  if (fam$type == "logit") return(pg_mean(eval_decl(cm, k, fam$size, values), eta))
  if (fam$type == "probit") return(probit_latent_mean(decl_target(cm, k, values), eta))
  NULL
}

# 合併過的列代表好幾列（R/collapse.R）：每列的次數，除以它那一類的人數。沒有合併時是 NULL
row_freq <- function(setup, k) setup$row_freq[[as.character(k)]]

# 每列的量（向量，或列 × 節點的矩陣）乘上次數
freq_rows <- function(setup, k, x) {
  f <- row_freq(setup, k)
  if (is.null(f)) x else x * f
}

# 子宣告 k 每一列在第 q 個節點的權重
node_weight <- function(setup, weights, k, q) freq_rows(setup, k, weights[latent_elem(setup, k), q])

# 子宣告每一列讀的積分變數元素（離散積分變數的先驗宣告：每列定義的元素）
latent_elem <- function(setup, k) {
  if (isTRUE(setup$joint)) return(setup$row_unit[[as.character(k)]])
  if (isTRUE(setup$prior_varies) && k == setup$latent_prior) return(setup$latent_prior_elem)
  ch <- Filter(\(c) c$decl == k, setup$latent_children)
  ch[[1]]$elem
}

expected_prior_normal_part <- function(cm, setup, b, values, weights) {
  k <- b$prior_decl
  e <- cm$elem_of_row[[k]]
  rows <- latent_elem(setup, k)
  if (anyNA(rows)) stop(sprintf("jaba: every row of the prior of `%s` must read the enumerated variable", b$var), call. = FALSE)
  prec <- numeric(b$n_elem)
  num <- numeric(b$n_elem)
  for (q in seq_len(nrow(setup$nodes))) {
    a <- decl_args(cm, k, set_node(setup, values, q))
    w <- weights[rows, q]
    prec <- prec + sum_by(w / a$sd^2, e, b$n_elem)
    num <- num + sum_by(w * a$mean / a$sd^2, e, b$n_elem)
  }
  list(prec = prec, num = num)
}

# 貝氏 lasso 的 CM 步（MAP）：子宣告給出期望目標的二次下界 -prec x^2 / 2 + num x（PG 與 probit 是 EM 的
# 下界，常態是精確的），加上 Laplace 先驗 -|x - mu| / s，逐元素的精確最大值是軟門檻
# x = mu + S(num / prec - mu, 1 / (s prec))。下界在目前值相切，所以目標不會下降。ML 時不用先驗，同 cm_normal()
cm_lasso <- function(cm, setup, b, values, weights) {
  if (!setup$use_prior) return(cm_normal(cm, setup, b, values, weights, with_prior = FALSE))
  part <- cm_normal(cm, setup, b, values, weights, with_prior = FALSE, part_only = TRUE)
  la <- laplace_args(cm, b, values)
  z <- part$num / part$prec - la$mu
  x <- la$mu + sign(z) * pmax(abs(z) - 1 / (la$s * part$prec), 0)
  x <- ifelse(is.finite(x) & part$prec > 0, x, values[[b$var]])
  values[[b$var]][] <- x
  values
}

cm_normal <- function(cm, setup, b, values, weights, with_prior = setup$use_prior, part_only = FALSE) {
  part <- if (b$prior_decl %in% setup$weighted_decls) {
    # 先驗讀到積分變數（EMVS：lam ~ normal(0, sqrt(gam v1 + (1 - gam) v0))，gam 列舉）：先驗是模型的一部分，
    # ML 也要算，而且對節點取期望，精確度是 E[1 / sd^2]
    expected_prior_normal_part(cm, setup, b, values, weights)
  } else if (with_prior) {
    prior_normal_part(cm, b, values)
  } else {
    list(prec = numeric(b$n_elem), num = numeric(b$n_elem))
  }
  for (child in b$children) {
    on_latent <- child$decl %in% setup$weighted_decls
    if (on_latent) {
      p <- child_normal_part_affine(cm, setup, b, child, values, weights)
      if (!is.null(p)) {
        part$prec <- part$prec + p$prec
        part$num <- part$num + p$num
        next
      }
    }
    if (on_latent && !is.null(stacked_of(setup)) && !isTRUE(child$dynamic)) {
      p <- child_normal_part_nodes(cm, setup, b, child, values, weights)
      if (!is.null(p)) {
        part$prec <- part$prec + p$prec
        part$num <- part$num + p$num
        next
      }
    }
    n_q <- if (on_latent) nrow(setup$nodes) else 1
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      aug <- expected_aug(cm, child$decl, values_q)
      p <- child_normal_part(cm, b, child, values_q, aug, weight = w)
      part$prec <- part$prec + p$prec
      part$num <- part$num + p$num
    }
  }
  # multi_normal 子宣告（平均讀到這個區塊）：反應就是積分變數且右側不含積分變數時，期望貢獻只要事後平均；否則對節點加權
  part <- add_mvn_mean_parts(cm, b, values, part, part_fun = \(child) {
    if (!child$decl %in% setup$weighted_decls) return(mvn_mean_part(cm, b, child, values))
    rhs_vars <- unlist(lapply(jaba.graph::ir_dist_args(cm$ir$decls[[child$decl]]), all.vars))
    if (child$target %in% setup$latent && is.null(setup$freq) && !any(rhs_vars %in% setup$latent)) {
      z <- latent_posterior_mean(setup, weights)
      if (isTRUE(setup$joint)) z <- z[, setup$parts[[child$target]]$cols, drop = FALSE]
      return(mvn_mean_part(cm, b, child, values, z = z))
    }
    total <- NULL
    for (q in seq_len(nrow(setup$nodes))) {
      vq <- set_node(setup, values, q)
      w <- node_weight(setup, weights, child$decl, q)
      p <- mvn_mean_part(cm, b, child, vq, weight = w)
      total <- if (is.null(total)) p else list(Q = total$Q + p$Q, num = total$num + p$num)
    }
    total
  })
  if (part_only) return(part)
  if (!is.null(part$Q)) {
    x0 <- as.numeric(values[[b$var]])
    # fix() 固定的元素當成已知
    free <- rep_len(b$free %||% TRUE, length(x0))
    x <- x0
    x[free] <- tryCatch(solve(part$Q[free, free, drop = FALSE], part$num[free] - part$Q[free, !free, drop = FALSE] %*% x0[!free]),
      error = function(e) x0[free])
    if (any(!is.finite(x))) x <- x0
    lo <- rep_len(sup_side(b$support, 1), length(x))
    hi <- rep_len(sup_side(b$support, 2), length(x))
    lo[!free] <- hi[!free] <- x0[!free]
    if (any(x < lo | x > hi)) x <- box_qp(part$Q, part$num, x0, lo, hi)
    values[[b$var]][] <- x
    return(values)
  }
  x <- part$num / part$prec
  x <- pmin(pmax(x, sup_side(b$support, 1)), sup_side(b$support, 2))
  # 資料沒有提供資訊的元素（例如 a = 0 時的 b）保留原值，目標函數不會因此下降
  x <- ifelse(is.finite(x) & part$prec > 0, x, values[[b$var]])
  values[[b$var]][] <- x
  values
}

# 有範圍的二次式 -x'Qx / 2 + num'x 的最大值：逐座標的精確最大值，每一步都不下降。
# 直接把無限制的解夾進範圍不是最大值，有時還比原來低
box_qp <- function(Q, num, x, lo, hi, max_sweep = 500) {
  x <- pmin(pmax(x, lo), hi)
  for (it in seq_len(max_sweep)) {
    old <- x
    for (j in seq_along(x)) {
      if (Q[j, j] > 0) x[j] <- min(max((num[j] - sum(Q[j, -j] * x[-j])) / Q[j, j], lo[j]), hi[j])
    }
    if (max(abs(x - old)) <= 1e-12 * max(1, abs(x))) break
  }
  x
}

# ---- CM 步：精確度區塊（Gamma 共軛，期望目標的精確最大值）-------------------------

# 期望目標在 x 上是 (shape - 1) log x - rate x（map）或 shape log x - rate x（ml），
# 子宣告的 shape、rate 用節點權重取期望。眾數是 (shape - 1) / rate 或 shape / rate
cm_gamma <- function(cm, setup, b, values, weights) {
  part <- if (b$prior_decl %in% setup$weighted_decls) {
    k <- b$prior_decl
    rows <- latent_elem(setup, k)
    if (anyNA(rows)) stop(sprintf("jaba: every row of the prior of `%s` must read the integrated variable", b$var), call. = FALSE)
    sh <- rt <- numeric(b$n_elem)
    for (q in seq_len(nrow(setup$nodes))) {
      pr <- prior_gamma_part(cm, b, set_node(setup, values, q))
      wq <- numeric(b$n_elem)
      wq[cm$elem_of_row[[k]]] <- weights[rows, q]
      sh <- sh + wq * pr$shape
      rt <- rt + wq * pr$rate
    }
    list(shape = sh, rate = rt)
  } else if (setup$use_prior) {
    prior_gamma_part(cm, b, values)
  } else {
    list(shape = numeric(b$n_elem), rate = numeric(b$n_elem))
  }
  has_prior <- setup$use_prior || (b$prior_decl %in% setup$weighted_decls)
  for (child in b$children) {
    on_latent <- child$decl %in% setup$weighted_decls
    fast <- if (on_latent) child_gamma_part_affine(cm, setup, b, child, values, weights)
    if (!is.null(fast)) {
      part$shape <- part$shape + fast$shape
      part$rate <- part$rate + fast$rate
    }
    n_q <- if (!is.null(fast)) 0 else if (on_latent) nrow(setup$nodes) else 1
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      p <- child_gamma_part(cm, b, child, values_q, weight = w)
      part$shape <- part$shape + p$shape
      part$rate <- part$rate + p$rate
    }
    x <- laplace_x(cm, setup, child$decl, values)
    if (!is.null(x)) {
      rows <- !is.na(child$elem)
      part$rate <- part$rate + sum_by(x[rows] / 2 * precision_coef(cm, b$var, child, values), child$elem[rows], b$n_elem)
    }
  }
  # gamma：x 的期望目標是 (shape - 1) log x - rate x（ml 時 shape log x - rate x）
  # invgamma：-(shape + 1) log x - rate / x（ml 時 -shape log x - rate / x）
  prior_term <- if (has_prior) 1 else 0
  x <- if (b$update == "gamma") (part$shape - prior_term) / part$rate else part$rate / (part$shape + prior_term)
  # 眾數不在 (0, Inf) 內（資料太少）時保留原值，目標函數不會因此下降
  x <- ifelse(is.finite(x) & x > 0, x, values[[b$var]])
  values[[b$var]][] <- x
  values
}

# ---- CM 步：Dirichlet 與 Beta 區塊（期望目標的精確最大值）-------------------------

# 子宣告的期望部分：積分變數的子宣告（含離散積分變數的先驗）在每個節點算一次，乘上節點權重
expected_parts <- function(cm, setup, b, values, weights, part_fun) {
  total <- NULL
  for (child in b$children) {
    on_latent <- child$decl %in% setup$weighted_decls
    n_q <- if (on_latent) nrow(setup$nodes) else 1
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      p <- part_fun(cm, b, child, values_q, weight = w)
      total <- if (is.null(total)) p else Map(`+`, total, p)
    }
  }
  total
}

# Dirichlet：期望目標是 Σ (alpha_k - 1 + n_k) log w_k（ml 時 Σ n_k log w_k），眾數 w_k ∝ 分子
cm_dirichlet <- function(cm, setup, b, values, weights) {
  counts <- expected_parts(cm, setup, b, values, weights, \(cm, b, child, values, weight) {
    list(n = child_dirichlet_part(cm, b, child, values, weight))
  })$n %||% numeric(b$n_elem)
  prior_term <- if (b$prior_decl %in% setup$weighted_decls) {
    rows <- latent_elem(setup, b$prior_decl)
    if (anyNA(rows) || length(rows) != 1) stop(sprintf("jaba: prior of `%s` cannot vary across multiple units", b$var), call. = FALSE)
    pr <- numeric(b$n_elem)
    for (q in seq_len(nrow(setup$nodes))) {
      pr <- pr + weights[rows, q] * (ddirch_alpha(cm, b$prior_decl, set_node(setup, values, q)) - 1)
    }
    pr
  } else if (setup$use_prior) {
    ddirch_alpha(cm, b$prior_decl, values) - 1
  } else {
    0
  }
  # fix() 固定的機率向量不在 rows 裡，先驗也沒有它們的列
  fixed <- setdiff(seq_len(b$n_elem), unlist(simplex_rows(b)))
  prior_term <- replace(rep_len(prior_term, b$n_elem), fixed, 0)
  num <- counts + prior_term
  # alpha < 1 而且次數不夠：密度在 0 那一側沒有上界，沒有眾數
  if (any(prior_term < 0 & num <= 0)) {
    k <- which.min(num)
    stop(sprintf(paste0("jaba: the posterior of `%s` has no mode. Its dirichlet prior has alpha = %.3g, below 1, for component %d, ",
      "and the expected count there is %.3g, so the density goes up without limit as %s[%d] goes to 0. ",
      "Use alpha of at least 1, prior = \"ml\", or cond_gibbs()"), b$var, prior_term[k] + 1, k, counts[k], b$var, k), call. = FALSE)
  }
  num <- pmax(num, 0)
  values[[b$var]][] <- simplex_normalize(b, num, values[[b$var]])
  values
}

# Beta：期望目標是 (a - 1 + s) log p + (b - 1 + f) log(1 - p)（ml 時不含先驗），眾數是 (a - 1 + s) / (a + b - 2 + s + f)
cm_beta <- function(cm, setup, b, values, weights) {
  part <- expected_parts(cm, setup, b, values, weights, child_beta_part) %||%
    list(a = numeric(b$n_elem), b = numeric(b$n_elem))
  if (b$prior_decl %in% setup$weighted_decls) {
    k <- b$prior_decl
    rows <- latent_elem(setup, k)
    if (anyNA(rows)) stop(sprintf("jaba: every row of the prior of `%s` must read the integrated variable", b$var), call. = FALSE)
    for (q in seq_len(nrow(setup$nodes))) {
      pr <- prior_beta_part(cm, b, set_node(setup, values, q))
      wq <- numeric(b$n_elem)
      wq[cm$elem_of_row[[k]]] <- weights[rows, q]
      part$a <- part$a + wq * (pr$a - 1)
      part$b <- part$b + wq * (pr$b - 1)
    }
  } else if (setup$use_prior) {
    pr <- prior_beta_part(cm, b, values)
    part$a <- part$a + pr$a - 1
    part$b <- part$b + pr$b - 1
  }
  has_prior <- setup$use_prior || (b$prior_decl %in% setup$weighted_decls)
  old_x <- values[[b$var]]
  lo_edge <- if (has_prior) 1e-12 else 0
  hi_edge <- if (has_prior) 1 - 1e-12 else 1
  cand <- ifelse(part$a > 0 & part$b > 0, part$a / (part$a + part$b),
    ifelse(part$a <= 0 & part$b > 0, lo_edge,
      ifelse(part$b <= 0 & part$a > 0, hi_edge, old_x)))
  q_val <- \(p) weighted_ll(part$a, log(p)) + weighted_ll(part$b, log(1 - p))
  ok <- is.finite(cand) & cand >= 0 & cand <= 1 & is.finite(q_val(cand)) & (q_val(cand) >= q_val(old_x))
  values[[b$var]][] <- ifelse(ok, cand, old_x)
  values
}

# ---- CM 步：多變量常態與共變數矩陣 ------------------------------------------------

# 多變量常態參數（沒有積分時的事後眾數）：和 cm_normal() 同樣的二次下界，每個單位解 Q x = b
cm_mvnormal <- function(cm, setup, b, values, weights) {
  parts <- function(child) {
    on_latent <- child$decl %in% setup$weighted_decls
    n_q <- if (on_latent) nrow(setup$nodes) else 1
    total <- NULL
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      p <- child_mvn_part(cm, b, child, values_q, expected_aug(cm, child$decl, values_q), weight = w,
        push = laplace_row_slope(cm, setup, child$decl, values_q, q))
      total <- if (is.null(total)) p else list(Q = total$Q + p$Q, num = total$num + p$num)
    }
    total
  }
  part <- mvn_conditional(cm, b, values, NULL, with_prior = setup$use_prior, part_fun = parts)
  x <- t(vapply(seq_len(b$n_units), \(i) {
    out <- tryCatch(solve(part$Q[, , i], part$num[i, ]), error = function(e) rep(NA_real_, b$dim))
    if (any(!is.finite(out))) values[[b$var]][b$unit_elems[i, ]] else out
  }, numeric(b$dim)))
  values[[b$var]][as.vector(b$unit_elems)] <- as.vector(matrix(x, b$n_units))
  values
}

# 共變數矩陣的眾數。逆 Wishart：scale / (df + p + 1)（ml：S / n）。
# Wishart（精確度）：(df - p - 1) scale（ml：n S^-1）
# 積分變數的先驗宣告是子宣告時（ECM 估 Phi），S 與 n 用節點權重取期望
cm_mat <- function(cm, setup, b, values, weights) {
  part <- expected_parts(cm, setup, b, values, weights, \(...) child_mat_part(...)[c("S", "n")])
  if (is.null(part)) return(values)
  S <- part$S
  n <- part$n
  a <- mat_prior(cm, b$prior_decl, values)
  p <- b$dim
  x <- tryCatch({
    if (b$update == "invwishart") {
      if (setup$use_prior) (a$scale + S) / (a$df + n + p + 1) else S / n
    } else {
      if (setup$use_prior) (a$df + n - p - 1) * solve(solve(a$scale) + S) else n * solve(S)
    }
  }, error = function(e) matrix(NA_real_, p, p))
  ok <- all(is.finite(x)) && all(eigen((x + t(x)) / 2, symmetric = TRUE, only.values = TRUE)$values > 0)
  if (ok) values[[b$var]][] <- x
  values
}

# ---- CM 步：其他區塊（逐元素牛頓法，只接受上升的步） -------------------------------

# 先驗對區塊（或單位）期望目標的貢獻：若先驗本身讀到積分變數（如 EMVS），ML/MAP 都要對節點權重取期望
expected_prior_target <- function(cm, setup, k, values, weights, group, n_out) {
  if (k %in% setup$weighted_decls) {
    out <- numeric(n_out)
    rows <- !is.na(group)
    for (q in seq_len(nrow(setup$nodes))) {
      vq <- set_node(setup, values, q)
      w <- node_weight(setup, weights, k, q)[rows]
      ll <- decl_loglik(cm, k, vq)[rows]
      out <- out + sum_by(weighted_ll(w, ll), group[rows], n_out)
    }
    return(out)
  }
  if (!setup$use_prior) return(numeric(n_out))
  rows <- !is.na(group)
  sum_by(decl_loglik(cm, k, values)[rows], group[rows], n_out)
}

expected_group_prior <- function(cm, setup, g, values, weights) {
  out <- group_order(cm, g, values)
  for (i in seq_along(g$vars)) {
    k <- g$blocks[[i]]$prior_decl
    out <- out + expected_prior_target(cm, setup, k, values, weights, g$unit[[i]][cm$elem_of_row[[k]]], g$n_unit)
  }
  out
}

# 區塊每個元素的期望目標（積分變數的子宣告用節點權重平均）
expected_block_target <- function(cm, setup, b, values, weights) {
  out <- order_penalty(cm, b, values[[b$var]]) +
    expected_prior_target(cm, setup, b$prior_decl, values, weights, cm$elem_of_row[[b$prior_decl]], b$n_elem)
  for (child in b$children) {
    if (child$decl %in% setup$weighted_decls && !isTRUE(child$dynamic)) {
      ch <- child_at(cm, child, values)
      rows <- !is.na(ch$elem)
      wl <- affine_loglik(cm, setup, child$decl, values, latent_elem(setup, child$decl), W = weights)
      if (!is.null(wl)) {
        out <- out + sum_by(wl[rows], ch$elem[rows], b$n_elem)
        next
      }
    }
    if (child$decl %in% setup$weighted_decls) {
      for (q in seq_len(nrow(setup$nodes))) {
        values_q <- values
        values_q <- set_node(setup, values_q, q)
        ch <- child_at(cm, child, values_q)
        rows <- !is.na(ch$elem)
        w <- node_weight(setup, weights, child$decl, q)[rows]
        ll <- decl_loglik(cm, child$decl, values_q)[rows]
        out <- out + sum_by(weighted_ll(w, ll), ch$elem[rows], b$n_elem)
      }
    } else {
      ch <- child_at(cm, child, values)
      rows <- !is.na(ch$elem)
      ll <- decl_loglik(cm, child$decl, values)[rows]
      out <- out + sum_by(ll, ch$elem[rows], b$n_elem)
    }
  }
  out + laplace_target(cm, setup, b, values, "elem", b$n_elem)
}

# 權重乘上對數概似。權重是 0 的節點不算：機率在數值上到了 0 或 1 時那裡的對數概似是 -Inf，
# 0 * -Inf 是 NaN，整個區塊的期望值就壞了（CM 步完全不動，卻看起來像收斂）
weighted_ll <- function(w, ll) {
  out <- w * ll
  if (anyNA(out)) out[w == 0] <- 0
  out
}

# 期望值算不出來的區塊不會更新。只警告一次，不要讓它看起來像收斂
warn_not_number <- function(cm, v, f, setup = NULL) {
  if (isTRUE(setup$trial_env$active)) return(invisible())
  key <- paste0("nan_", v)
  if (!anyNA(f) || is.null(cm$memo) || !is.null(cm$memo[[key]])) return(invisible())
  cm$memo[[key]] <- TRUE
  warning(sprintf("jaba: the expected log likelihood of `%s` is not a number at the current values; these elements are not updated", v),
    call. = FALSE)
}

# 一組區塊的步長上限（step_limit()）：每個單位整條步乘上同一個倍數，方向不變
group_step_scale <- function(g, step, u) {
  k <- numeric(length(step)) + 1
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i
    k[r] <- pmin(1, step_limit(u[r], sup_at(g$blocks[[i]]$support, g$tab$elem[r])) / abs(step[r]))
  }
  k[is.nan(k)] <- 1
  low <- rep(1, g$n_unit)
  m <- tapply(k, g$tab$unit, min)
  low[as.integer(names(m))] <- m
  low[g$tab$unit]
}

cm_newton <- function(cm, setup, b, values, weights, n_steps = 10, h = 1e-4) {
  if (!is.null(b$unit)) return(cm_newton_unit(cm, setup, b, values, weights, min(n_steps, 3), h))
  f <- function(u) {
    values[[b$var]][] <- elem_from_free(b, u)
    expected_block_target(cm, setup, b, values, weights)
  }
  u <- elem_to_free(b, values[[b$var]])
  f0 <- f(u)
  warn_not_number(cm, b$var, f0, setup)
  for (s in seq_len(n_steps)) {
    d <- diff_pair(f, u, f0, h, setup$sizes, b$var)
    step <- worth_step(newton_move(d$grad, d$hess, u, b$support) * (b$free %||% 1), d$grad, f0)
    if (all(step == 0)) break
    for (halving in 1:30) {
      if (all(step == 0)) break
      f_new <- f(u + step)
      better <- is.finite(f_new) & f_new >= f0
      better[is.na(better)] <- FALSE
      u[better] <- u[better] + step[better]
      f0[better] <- f_new[better]
      step[better] <- 0
      step <- step / 2
    }
  }
  values[[b$var]][] <- elem_from_free(b, u)
  values
}

#' @export
print.jaba_cond_ecm <- function(x, ...) {
  top <- utils::tail(x$objective, 1)
  direct <- !identical(x$algorithm %||% "ecm", "ecm")
  cat(sprintf("jaba %s (%s): %d iterations, converged = %s, objective = %s\n",
    if (direct) x$algorithm else "ECM", x$prior, x$iterations, x$converged, if (is.finite(top)) sprintf("%.6f", top) else "not a finite number"))
  lap <- x$setup$laplace
  if (!is.null(lap)) cat(sprintf("Integrated out (Laplace): %s\n", paste(sprintf("%s (%d)", lap$vars, as.integer(lap$n)), collapse = ", ")))
  if (length(x$zero_sd$flat) > 0) cat(sprintf("%s is 0: the curve is a straight line\n", paste(x$zero_sd$flat, collapse = ", ")))
  if (!is.null(x$n_nodes)) {
    exact <- names(x$n_nodes) %in% (if (isTRUE(x$adaptive)) x$setup$exact_vars)
    grid <- sprintf("%s %d", names(x$n_nodes), x$n_nodes)
    grid[exact] <- sprintf("%s %d (exact given %s)", names(x$n_nodes), x$n_nodes, paste(names(x$n_nodes)[!exact], collapse = ", "))[exact]
    cat(sprintf("Nodes: %s%s\n", paste(grid, collapse = ", "), if (isTRUE(x$adaptive)) sprintf("; placed for every person, %d times", NROW(x$phases)) else ""))
  }
  if (length(x$not_stationary) > 0) {
    cat(sprintf("Not a maximum, the objective can still go up along: %s\n", paste(utils::head(x$not_stationary, 8), collapse = ", ")))
  }
  if (isTRUE(x$accelerate)) {
    cat(sprintf("SQUAREM: %d ECM steps, %d of %d extrapolations accepted\n",
      x$n_steps, x$n_accepted, x$iterations - NROW(x$phases)))
  }
  if (!is.null(x$n_patterns)) cat(sprintf("E-step on %d %s of %d persons\n", x$n_patterns,
    if (isTRUE(x$collapse$setup$by_score)) "classes (same items, prior and total score)" else "response patterns", nrow(x$weights)))
  if (length(x$drifting) > 0) {
    cat(sprintf("Still moving at a steady pace: %s\n", paste(utils::head(x$drifting, 8), collapse = ", ")))
    cat(if (identical(x$prior, "map")) "The maximum is probably on the boundary: use a tighter prior,\n" else
      "The ML estimate is probably on the boundary: use a weak prior (prior = \"map\"),\n")
    cat("or bound it (bounds = list(<variable> = c(lower, upper))) so the other parameters converge.\n")
  }
  if (length(x$at_bounds) > 0) {
    cat(sprintf("On a bound: %s\n", paste(utils::head(x$at_bounds, 8), collapse = ", ")))
  }
  if (isTRUE(x$identical_classes)) {
    cat("The classes are identical (the symmetric point, not a maximum): give `init` with different values per class.\n")
  }
  if (length(x$same_classes) > 0) {
    cat(sprintf("Classes %s have the same parameters: give `init` with different values for them, or use fewer classes.\n",
      show_class_groups(x$same_classes)))
  }
  tb <- setdiff(x$toward_boundary, x$at_bounds)
  if (length(tb) > 0) {
    cat(sprintf("Moved toward the boundary by line search (ML at infinity): %s\n", paste(utils::head(tb, 8), collapse = ", ")))
  }
  idle <- not_read(x)
  if (length(idle) > 0) {
    cat(sprintf("Not read by the likelihood, left at the starting value: %s\n", paste(c(utils::head(idle, 8), if (length(idle) > 8) "..."), collapse = ", ")))
  }
  print_held(x$cm)
  invisible(x)
}


# 沒收斂時最後幾次迭代還在動的元素：移動量和元素自己的大小比，留下最大的 0.3 倍以上，由大到小
still_moving <- function(fit) {
  U <- do.call(cbind, fit$history)
  if (NCOL(U) < 2) return(character())
  U <- U[, seq(max(1, ncol(U) - 10), ncol(U)), drop = FALSE]
  r <- abs(U[, ncol(U)] - U[, 1]) / pmax(abs(U[, ncol(U)]), abs(U[, 1]))
  r[!is.finite(r)] <- 0
  nm <- unlist(lapply(fit$plan[fit$setup$params], block_free_names), use.names = FALSE)
  o <- order(-r)
  nm[o[r[o] > 0.3 * max(r)]]
}

# 沒收斂時，最後 20 次迭代在無界尺度上一直往同一方向移動、而且步伐沒有等比縮小的元素。
# 線性收斂時步伐會等比縮小。步伐幾乎不縮小，通常是 ML 解落在邊界（例如某題的猜測機率趨近 0），
# EM 在邊界附近是次線性收斂，加一個弱先驗（prior = "map"）就會離開邊界
drifting_elements <- function(blocks, history) {
  if (length(history) < 21) return(character())
  U <- do.call(cbind, history)
  steps <- U[, -1, drop = FALSE] - U[, -ncol(U), drop = FALSE]
  monotone <- apply(steps, 1, \(x) all(x > 0) || all(x < 0))
  first <- abs(rowSums(steps[, 1:10, drop = FALSE]))
  last <- abs(rowSums(steps[, 11:20, drop = FALSE]))
  total <- first + last
  # 停在界上的元素在無界尺度上是 -Inf，差是 NaN，不參加比較
  top <- max(0, total[is.finite(total)])
  keep <- (monotone & last >= 0.8 * first & total >= 0.1 * top & total > 1e-6 & is.finite(total)) %in% TRUE
  nm <- unlist(lapply(blocks, block_free_names))
  unname(nm[keep][order(-total[keep])])
}


# bounds：使用者給的盒狀限制，和區塊原本的支撐取交集（CM 步本來就依支撐夾值）
apply_bounds <- function(plan, bounds, values, edge = FALSE) {
  if (is.null(bounds)) return(plan)
  for (v in names(bounds)) {
    b <- plan[[v]]
    if (is.null(b)) stop(sprintf("jaba: bounds names `%s`, which is not an estimated variable", v), call. = FALSE)
    if (!b$update %in% c("normal", "mh")) {
      stop(sprintf("jaba: bounds are available for normal and MH blocks; `%s` is a %s block", v, b$update),
        call. = FALSE)
    }
    r <- bounds[[v]]
    if (length(r) != 2 || !(r[1] < r[2])) stop(sprintf("jaba: bounds$%s must be c(lower, upper)", v), call. = FALSE)
    # fix() 固定的元素不受 bounds 限制
    free <- rep_len(b$free %||% TRUE, b$n_elem)
    x <- values[[v]][free]
    if (if (edge) any(x < r[1] | x > r[2]) else any(x <= r[1] | x >= r[2])) {
      stop(sprintf("jaba: starting values of `%s` must lie strictly inside its bounds", v), call. = FALSE)
    }
    b$support <- if (is.matrix(b$support)) {
      cbind(pmax(b$support[, 1], r[1]), pmin(b$support[, 2], r[2]))
    } else {
      c(max(b$support[1], r[1]), min(b$support[2], r[2]))
    }
    held <- values[[v]][!free]
    if (any(held <= r[1] | held >= r[2])) {
      side <- \(s, i) rep_len(sup_side(s, i), b$n_elem)
      old <- plan[[v]]$support
      b$support <- cbind(ifelse(free, side(b$support, 1), side(old, 1)), ifelse(free, side(b$support, 2), side(old, 2)))
      b$ordered_tr <- NULL
    }
    b$bounded <- TRUE
    plan[[v]] <- b
  }
  plan
}

# 在 bounds 外面的元素移到裡面（back_inside()）
move_inside <- function(cm, plan, bounds, values, edge = FALSE) {
  size <- param_sizes(cm)$size
  for (v in intersect(names(bounds), names(plan))) {
    r <- bounds[[v]]
    if (length(r) != 2 || !isTRUE(r[1] < r[2])) next
    s <- plan[[v]]$support
    range <- cbind(pmax(sup_side(s, 1), r[1]), pmin(sup_side(s, 2), r[2]))
    values[[v]][] <- back_inside(as.numeric(values[[v]]), if (nrow(range) == 1) as.numeric(range) else range, size[[v]], edge)
  }
  enforce_fixed(cm, values)
}

elements_at_bounds <- function(blocks, values) {
  out <- character()
  for (b in blocks) {
    if (!isTRUE(b$bounded)) next
    x <- values[[b$var]]
    hit <- (abs(x - sup_side(b$support, 1)) < 1e-10 | abs(x - sup_side(b$support, 2)) < 1e-10) & rep_len(b$free %||% TRUE, length(x))
    out <- c(out, block_names(b, length(x))[hit])
  }
  out
}


# 停在宣告的範圍邊上的元素（截斷的先驗、變異數 0、機率 0 或 1），使用者沒有另外給 bounds 的那些區塊
elements_at_limits <- function(blocks, values) {
  as.character(unlist(lapply(blocks, \(b) {
    if (isTRUE(b$bounded) || !b$update %in% grid_updates || !is.null(b$ordered_tr) || all(sup_open(b$support))) return(NULL)
    x <- as.numeric(values[[b$var]])
    u <- to_free(x, b$support)
    hit <- (!is.finite(u) | abs(u) > 30) & !rep_len(sup_open(b$support), length(x)) & rep_len(b$free %||% TRUE, length(x))
    block_names(b, length(x))[hit]
  })))
}

# 有範圍的區塊裡一直往邊界漂移的元素，直接設到漂移方向那一側的範圍（外插到極限）。
# 只有目標函數沒有下降時才接受，所以仍是 GEM，單調性不變
jump_to_bounds <- function(blocks, state, history, evaluate) {
  if (!any(vapply(blocks, \(b) isTRUE(b$bounded), logical(1)))) return(NULL)
  drift <- drifting_elements(blocks, history)
  if (length(drift) == 0) return(NULL)
  U <- do.call(cbind, history)
  direction <- sign(U[, ncol(U)] - U[, ncol(U) - 1])
  values <- state$values
  pos <- 0
  moved <- FALSE
  for (b in blocks) {
    n <- block_n_free(b)
    if (isTRUE(b$bounded)) {
      nm <- block_names(b, n)
      hit <- which(nm %in% drift)
      for (e in hit) {
        values[[b$var]][e] <- rep_len(sup_side(b$support, if (direction[pos + e] < 0) 1 else 2), n)[e]
        moved <- TRUE
      }
    }
    pos <- pos + n
  }
  if (!moved) return(NULL)
  new <- evaluate(values)
  if (is.finite(new$objective) && new$objective >= state$objective) new else NULL
}


# ECME 式的步驟：EM 在漂移方向上只會慢慢爬（似然差距約以 1/k 縮小）。
# 在漂移元素構成的子空間，對觀察資料目標函數本身取牛頓方向（數值梯度與 Hessian），
# 再沿這個方向做步長加倍的線搜尋：指數尾巴上每加倍一次差距就縮小一截，幾次求值就走完。
# 只接受目標函數上升的結果，所以仍是 GEM，單調性不變。
# Hessian 要 2 * k^2 次求值，k 是漂移元素的個數。超過 1000 次就不做：這麼多元素一起動是整體走得慢，不是有元素往邊界去。
# 潛在變數也用聯合眾數估時 k 可以上千，做一次要幾百萬次求值
newton_on_drift <- function(blocks, state, history, evaluate, h = 1e-2, max_double = 12) {
  drift <- drifting_elements(blocks, history)
  if (length(drift) == 0) return(NULL)
  nm <- unlist(lapply(blocks, block_free_names))
  u0 <- ecm_pack(blocks, state$values)
  idx <- match(drift, nm)
  idx <- idx[is.finite(u0[idx])]
  k <- length(idx)
  if (k == 0 || 2 * k^2 > 1000) return(NULL)
  f <- function(x) {
    u <- u0
    u[idx] <- x
    s <- evaluate(ecm_unpack(blocks, u, state$values))
    if (!is.finite(s$objective)) s$objective <- -Inf
    s
  }
  x0 <- u0[idx]
  f0 <- state$objective
  E <- diag(h, k)
  fp <- vapply(seq_len(k), \(j) f(x0 + E[, j])$objective, numeric(1))
  fm <- vapply(seq_len(k), \(j) f(x0 - E[, j])$objective, numeric(1))
  if (!all(is.finite(c(fp, fm)))) return(NULL)
  g <- (fp - fm) / (2 * h)
  H <- diag((fp - 2 * f0 + fm) / h^2, k)
  for (i in seq_len(k - 1)) for (j in (i + 1):k) {
    H[i, j] <- H[j, i] <- (f(x0 + E[, i] + E[, j])$objective - f(x0 + E[, i] - E[, j])$objective -
      f(x0 - E[, i] + E[, j])$objective + f(x0 - E[, i] - E[, j])$objective) / (4 * h^2)
  }
  ev <- eigen(-(H + t(H)) / 2, symmetric = TRUE)
  # 曲率不對的方向取絕對值，太小的給下限
  lam <- pmax(abs(ev$values), 1e-8 * max(abs(ev$values), 1e-8))
  d <- drop(ev$vectors %*% (crossprod(ev$vectors, g) / lam))
  if (!all(is.finite(d)) || sum(d * g) <= 0) d <- g
  best <- NULL
  best_f <- f0
  step <- 1
  for (r in seq_len(max_double)) {
    s <- f(x0 + step * d)
    if (s$objective > best_f) {
      best <- s
      best_f <- s$objective
      step <- step * 2
    } else {
      break
    }
  }
  if (is.null(best)) {
    step <- 0.5
    for (r in 1:10) {
      s <- f(x0 + step * d)
      if (s$objective > f0) return(s)
      step <- step / 2
    }
  }
  best
}


# 單位區塊的期望目標（每個單位一個值）。有一次求值所有節點的路徑時用它
expected_unit_target <- function(cm, setup, b, values, weights) {
  out <- order_penalty(cm, b, values[[b$var]]) +
    expected_prior_target(cm, setup, b$prior_decl, values, weights, b$unit[cm$elem_of_row[[b$prior_decl]]], b$n_unit)
  out + expected_children_target(cm, setup, b, values, weights)
}

# 上面的子宣告部分
expected_children_target <- function(cm, setup, b, values, weights) {
  out <- numeric(b$n_unit)
  for (ch in b$children) {
    rows <- !is.na(ch$unit_row)
    if (ch$decl %in% setup$weighted_decls) {
      le <- latent_elem(setup, ch$decl)[rows]
      wl <- affine_loglik(cm, setup, ch$decl, values, latent_elem(setup, ch$decl), W = weights)
      if (!is.null(wl)) {
        out <- out + sum_by(wl[rows], ch$unit_row[rows], b$n_unit)
        next
      }
      ll <- if (!is.null(stacked_of(setup))) decl_loglik_nodes(cm, setup, ch$decl, values, stacked_of(setup))
      if (!is.null(ll)) {
        wl <- weighted_ll(weights[le, , drop = FALSE], freq_rows(setup, ch$decl, ll)[rows, , drop = FALSE])
        out <- out + sum_by(rowSums(wl), ch$unit_row[rows], b$n_unit)
      } else {
        for (q in seq_len(nrow(setup$nodes))) {
          values_q <- set_node(setup, values, q)
          ll <- freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, values_q))[rows]
          out <- out + sum_by(weighted_ll(weights[le, q], ll), ch$unit_row[rows], b$n_unit)
        }
      }
    } else {
      out <- out + sum_by(decl_loglik(cm, ch$decl, values)[rows], ch$unit_row[rows], b$n_unit)
    }
  }
  out + laplace_target(cm, setup, b, values, "unit_row", b$n_unit)
}

# 一組區塊（共用單位）每個單位的期望目標：各區塊的先驗加上子宣告（只算一次）
expected_group_target <- function(cm, setup, g, values, u, weights) {
  values <- group_set(g, values, u)
  out <- expected_group_prior(cm, setup, g, values, weights)
  for (i in seq_along(g$decls)) {
    b <- list(var = g$vars[1], n_unit = g$n_unit, children = list(list(decl = g$decls[i], unit_row = g$rows[[i]])))
    out <- out + expected_children_target(cm, setup, b, values, weights)
  }
  out
}

# 子宣告都是類別概似（部分給分、名目 logit、GRM）時的牛頓 CM 步：期望值、梯度、Hessian 走過資料一次算完，
# 試走一步再走一次。Hessian 每次都是新的，不必沿用舊的。不適用時回傳 NULL
cm_newton_fused <- function(cm, setup, g, values, weights, n_steps = 1, h = 1e-6) {
  weighted <- g$decls %in% setup$weighted_decls
  if (!all(weighted) || !all(vapply(g$decls, \(k) has_score(cm, k), logical(1)))) return(NULL)
  D <- g$D
  bump <- lapply(seq_len(D), \(k) g$tab$pos == k)
  has_prior <- setup$use_prior || any(vapply(g$blocks, \(b) b$prior_decl %in% setup$weighted_decls, logical(1)))
  own <- function(values) expected_group_prior(cm, setup, g, values, weights)
  score <- function(u, moves = TRUE) {
    base <- group_set(g, values, u)
    moved <- if (moves) lapply(bump, \(b) group_set(g, values, u + h * b)) else list()
    out <- 0
    for (i in seq_along(g$decls)) {
      k <- g$decls[i]
      s <- affine_score(cm, setup, k, base, moved, h, latent_elem(setup, k), weights, g$rows[[i]], g$n_unit, moves)
      if (is.null(s)) return(NULL)
      out <- out + s
    }
    out[, 1] <- out[, 1] + own(base)
    out
  }
  at <- cbind(g$tab$unit, g$tab$pos)
  u <- group_free(g, values)
  low <- which(lower.tri(diag(D), TRUE), arr.ind = TRUE)
  low <- low[order(low[, 1], low[, 2]), , drop = FALSE]
  for (s in seq_len(n_steps)) {
    now <- score(u)
    if (is.null(now)) return(NULL)
    f0 <- now[, 1]
    G <- now[, 1 + seq_len(D), drop = FALSE]
    H <- array(0, c(g$n_unit, D, D))
    for (r in seq_len(nrow(low))) H[, low[r, 1], low[r, 2]] <- H[, low[r, 2], low[r, 1]] <- now[, 1 + D + r]
    if (has_prior) {
      # 先驗的導數只有參數那麼多個元素，用差分
      h2 <- 1e-3
      f <- function(u) expected_group_prior(cm, setup, g, group_set(g, values, u), weights)
      p0 <- f(u)
      plus <- lapply(bump, \(b) f(u + h2 * b))
      for (i in seq_len(D)) {
        minus <- f(u - h2 * bump[[i]])
        d1 <- (plus[[i]] - minus) / (2 * h2)
        d2 <- -(plus[[i]] - 2 * p0 + minus) / h2^2
        G[, i] <- G[, i] + ifelse(is.finite(d1), d1, 0)
        H[, i, i] <- H[, i, i] + ifelse(is.finite(d2), d2, 0)
      }
    }
    G[!is.finite(G)] <- 0
    L <- curvature_chol(g, H, absolute = TRUE)
    step <- solve_upper(L, solve_lower(L, G))
    # 預期的增量比捨入誤差還小的單位已經到頂，不用再試
    left <- rowSums(step * G) > 1e-14 * (1 + abs(f0))
    left[is.na(left)] <- FALSE
    step <- step[at]
    step[!is.finite(step) | !left[g$tab$unit]] <- 0
    step <- step * group_step_scale(g, step, u)
    for (halving in 1:30) {
      if (!any(left)) break
      sc <- score(u + step, FALSE)
      if (is.null(sc)) {
        step <- step / 2
        next
      }
      f_new <- sc[, 1]
      take <- left & is.finite(f_new) & f_new >= f0
      m <- take[g$tab$unit]
      u[m] <- u[m] + step[m]
      left <- left & !take
      step[m] <- 0
      step <- step / 2
    }
  }
  group_set(g, values, u)
}


# 一組區塊的 CM 步：每個單位對自己的所有元素走聯合牛頓步，只接受上升的步。
# 梯度用中央差分（2 D 次求值，順便得到對角的二階差分）。非對角的二階差分要再 D (D - 1) / 2 次，
# 所以 Hessian 存在 cache 裡，前三次每次更新，之後每 5 次更新一次（弦牛頓法）。
# 不管 Hessian 新舊，梯度都是目前的，而且步要讓期望目標上升，所以固定點與單調性不變
cm_newton_group <- function(cm, setup, g, values, weights, cache, n_steps = 1, h = 1e-4) {
  fused <- cm_newton_fused(cm, setup, g, values, weights, n_steps)
  if (!is.null(fused)) return(fused)
  key <- paste(g$vars, collapse = "+")
  D <- g$D
  u <- group_free(g, values)
  f <- function(u) expected_group_target(cm, setup, g, values, u, weights)
  at <- cbind(g$tab$unit, g$tab$pos)
  f0 <- f(u)
  for (s in seq_len(n_steps)) {
    old <- cache[[key]]
    n <- (old$n %||% 0) + 1
    G <- matrix(0, g$n_unit, D)
    fresh <- n <= 3 || n %% 5 == 0
    H <- if (fresh) array(0, c(g$n_unit, D, D)) else old$H
    # 二階差分的步長大一點，捨入誤差才小
    h2 <- 1e-3
    bump <- lapply(seq_len(D), \(k) g$tab$pos == k)
    if (fresh) d <- lapply(bump, \(b) diff_pair(f, u, f0, h2, setup$sizes, key, b, g$tab$unit))
    for (k in seq_len(D)) {
      e <- which(bump[[k]])
      if (fresh) {
        G[cbind(g$tab$unit[e], k)] <- d[[k]]$grad[e]
        H[cbind(g$tab$unit[e], k, k)] <- -d[[k]]$hess[e]
      } else {
        dif <- (f(u + h * bump[[k]]) - f(u - h * bump[[k]]))[g$tab$unit]
        dif[abs(dif) <= 32 * .Machine$double.eps * (1 + abs(f0[g$tab$unit]))] <- 0
        G[cbind(g$tab$unit[e], k)] <- (dif / (2 * h))[e]
      }
    }
    if (fresh) {
      # 沒有第 k 個位置的單位沒有動，目標就是 f0。步長放大過的元素不算非對角的項
      used <- lapply(seq_len(D), \(k) bump[[k]] & d[[k]]$step == h2)
      plus <- lapply(seq_len(D), \(k) replace(f0, g$tab$unit[used[[k]]], d[[k]]$fp[used[[k]]]))
      for (i in seq_len(D)) for (j in seq_len(i - 1)) {
        H[, i, j] <- H[, j, i] <- -(f(u + h2 * (used[[i]] + used[[j]])) - plus[[i]] - plus[[j]] + f0) / h2^2
      }
    }
    G[!is.finite(G)] <- 0
    L <- if (fresh) curvature_chol(g, H, absolute = TRUE) else old$L
    if (!isTRUE(setup$trial_env$active)) cache[[key]] <- list(n = n, H = H, L = L)
    step <- solve_upper(L, solve_lower(L, G))
    left <- rowSums(step * G) > 1e-14 * (1 + abs(f0))
    left[is.na(left)] <- TRUE
    step <- step[at]
    step[!is.finite(step) | !left[g$tab$unit]] <- 0
    step <- step * group_step_scale(g, step, u)
    for (halving in 1:24) {
      if (!any(left)) break
      # 牛頓方向走不動的單位，最後幾次改走照對角曲率縮放的梯度
      if (halving == 17) {
        r <- left[g$tab$unit]
        diag_h <- vapply(seq_len(nrow(at)), \(i) H[at[i, 1], at[i, 2], at[i, 2]], numeric(1))
        grad_step <- numeric(length(u))
        for (i in seq_along(g$vars)) {
          v <- g$tab$var == i
          grad_step[v] <- newton_move(G[at][v], -diag_h[v], u[v], sup_at(g$blocks[[i]]$support, g$tab$elem[v]))
        }
        step[r] <- (grad_step / D)[r]
      }
      f_new <- f(u + step)
      take <- left & is.finite(f_new) & f_new >= f0
      m <- take[g$tab$unit]
      u[m] <- u[m] + step[m]
      f0[take] <- f_new[take]
      left <- left & !take
      step[m] <- 0
      if (!any(left)) break
      step <- step / 2
    }
  }
  group_set(g, values, u)
}

# 單位區塊的 CM 步：逐座標（每個單位的第 h 個元素）一維牛頓，只接受上升
cm_newton_unit <- function(cm, setup, b, values, weights, n_steps, h) {
  u <- elem_to_free(b, values[[b$var]])
  f <- function(u) {
    values[[b$var]][] <- elem_from_free(b, u)
    expected_unit_target(cm, setup, b, values, weights)
  }
  f0 <- f(u)
  for (s in seq_len(n_steps)) {
    for (p in seq_len(max(b$pos))) {
      sel <- b$pos == p & (b$free %||% TRUE)
      if (!any(sel)) next
      d <- diff_pair(f, u, f0, h, setup$sizes, b$var, sel, b$unit)
      step <- worth_step(newton_move(d$grad, d$hess, u, b$support), d$grad, f0[b$unit])
      step[!sel] <- 0
      for (halving in 1:30) {
        if (all(step == 0)) break
        f_new <- f(u + step)
        better <- is.finite(f_new) & f_new >= f0
        better[is.na(better)] <- FALSE
        moved <- sel & better[b$unit]
        upd <- better & tabulate(b$unit[sel & step != 0], b$n_unit) > 0
        u[moved] <- u[moved] + step[moved]
        f0[upd] <- f_new[upd]
        step[moved] <- 0
        step <- step / 2
      }
    }
  }
  values[[b$var]][] <- elem_from_free(b, u)
  values
}
