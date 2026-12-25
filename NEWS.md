# jaba 0.10.0

- `cond_ecm()` with a random effect or loadings written as `exp(lu) * z` starts at the size that the data suggest. With a response
  in small units (a proportion with a standard deviation of 0.05) or in units of 1e6, the random effect used to go to 0
  with `converged = TRUE`. A fit that stops with such an effect near 0 is now compared with larger values.
- The default start of `cond_ecm()` stays inside the range of every parameter. A correlation with a `uniform(-1, 1)` prior
  started outside, and the fit stopped with an error. With `bounds`, starting values from the data are moved inside the bounds.
- `student_t()`, `logistic()` and `asymmetric_laplace()` rows: the size of a parameter comes from the middle half of the data when outliers dominate the
  standard deviation. A t regression with an outlier of 1e6 residual scales stopped below the maximum with `converged = TRUE`.
- An adaptive grid that still moves a little after three placements gets Newton steps on the marginal objective. Random slopes with a small
  standard deviation stopped early, and their standard errors were too small (0.11 instead of 0.38 in an example).
- `cond_se()` places the nodes again for every difference along directions in which parameters cancel. With
  `u ~ normal(mu, su)` and a covariate 1000 standard deviations from 0, the standard errors were some hundred times too small.
  They agreed with lme4 in the random intercept models tried. Collinear covariates, and elements
  without a finite maximum (and those tied to them, as `a` and `b` in `a * (theta - b)`), get `NA` with a warning.
- `cond_gibbs()` warns when the effective sample size of a Metropolis parameter is below 40 in a chain of 1000 draws or more.
- Wrong estimates fixed: a predictor that bends far from 0 (`min(theta - b, 1.5)`, `ifelse(theta > 1.2, 1.2, theta)`)
  was taken for a straight line, because it was tried at a few numbers only. `cond_ecm()` then put persons with different
  answers in one group. The planner now reads the expression itself. A block inside `max()`, `abs()`, `ifelse()` or a
  function of your own gets a numerical update.
- Bounds with one value for each element (`lower = lo`, `uniform(lo, hi)`) hold for each element in every step of
  `cond_ecm()`, in `cond_se()` and in conditional ML. Before, the fit ended in `NaN` or stopped away from the maximum.
- Starting values lie inside the bounds for every distribution (`lognormal(0, 1, upper = 0.4)`, `beta(2, 3, lower = 0.8)`).
  An empty range, or a starting value of yours outside its range, stops with the name of the element.
- `cond_ecm()` refuses `b ~ uniform(-s, s)` with an unknown `s`. It gave a small `s` with `converged = TRUE`.
- A kink in an integrated variable (`min(t1 - b1, t2 - b2)`, `max()`, `abs()`) uses a dense fixed grid, as
  `asymmetric_laplace()` did. The adaptive grid gave a log likelihood that was wrong by 3 in an example.
  `cond_se()` gives `NA` with a warning for such a model. One of its numbers was 63 percent too small in an example.
- `quadrature(points = )` in the model now sets the number of nodes of `cond_ecm()`. It was ignored. `n_nodes` goes first.
  When `points` is too few on the grid, more nodes are used and a message says so.
- `cond_ecm()` stops for a likelihood that jumps in an integrated variable (`step(theta - b)`, `theta > b`,
  `ifelse(theta > 0, 0.5, theta)`). The result was wrong for every number of nodes. An `ifelse()` without a jump works.
- A truncated latent variable stops with the reason, and with a form that `cond_ecm()` can fit.
- Wrong estimates fixed in `cond_ecm()`: a latent variable or a class inside the thresholds or the discrimination of an
  ordinal response (`partial_credit(0, k[item, ] - theta[person])`, `k[z[person], ]`, `disc = a[z[person]]`) was held at
  its starting value, so mixture graded response and mixture partial credit models were wrong. `max()` and `min()` with several
  arguments (DINO, noncompensatory models) gave one number for all rows and nodes. `categorical(logit = )` with a
  function of theta that bends below 0 (`abs()`, `pmax()`) was taken for a straight line.
- `p ~ dirichlet(a, dim = J)` with one probability vector for each item, class or group works in `cond_gibbs()` and
  `cond_ecm()`: `p[item, ]`, `p[item, z[person], ]`, `w[g, ]`, `A[z1, ]`.
- `categorical(logit = lg[item, z[person], ])` works in `cond_ecm()`, and a prior bound with one value for each element
  (`lower = lo`) no longer ends in endless recursion.
- `cond_ecm()` says how to write a latent matrix (`dim = c(N, 2)`, a testlet effect `g[person, k]`) as separate variables.
- `cond_gibbs()` moves better for item response models. A new step proposes the slope and the difficulty (or intercept) of
  an item together. Items that nearly everybody solves used to get few effective draws. `cond_plan()` adds the step by
  itself, `cond_plan(cm, joint = FALSE)` leaves it out. The draws of these models are not the same numbers as before.
- `cond_gibbs()` draws more blocks exactly: a vector of coefficients (`X %*% beta`), the scale of an
  `asymmetric_laplace()`, a standard deviation or variance with a `half_t()` or `half_t_var()` prior, and a latent variable
  with an `asymmetric_laplace()` prior. They used a random walk before. `mh = "rw"` still does.
- The Metropolis steps of `cond_gibbs()` no longer depend on the units of the data. With a response in units of 1e8 or 1e-8, or
  a covariate in units of 1e-16, coefficients used to stay at their starting values, with wrong draws and no warning, or the
  sampler stopped. The first steps now come from the curvature of the conditional density, and burn-in tunes them over many
  orders of magnitude. The starting values of parameters with `flat()` and `half_flat()` priors come from the data. Normal,
  Student t, Poisson and logistic regressions and random slopes agreed with numerical integration for units from 1e-8 to 1e8.
  The draws of models with Metropolis steps are not the same numbers as before.
- `cond_gibbs()` draws an intercept and a slope together when the covariate is far from 0 (a year). They used to move very
  slowly. With `flat()` priors and a random intercept this can still happen; center the covariate then.
- The standard deviation of random effects with a `half_normal()` prior mixes better when the data say little about each effect.
- `cond_gibbs()` warns, and names the parameters, when the Metropolis steps are not tuned after the burn-in, when the draws
  still move in one direction, or when they hardly move.
- `cond_step_mala()` and `cond_gradient()` choose their step sizes in the units of the data.
- `cond_plan()` has new arguments. `joint = list(c("beta", "gamma"))` draws blocks as one vector.
  `marginalize = list(theta = "zeta")` draws `theta` with `zeta` summed out. `cut = list(theta = "lt")` leaves the times out
  of the draw of the abilities; `cond_ecm()` refuses such a plan.
- With `cut`, the normal blocks that read the cut variable are drawn together, so that they follow every new value of it. Drawn one
  after another they lag behind it, and the draws are off. A warning says when they cannot be drawn together.
- **`cond_gibbs(chains = )` starts the chains at different random points by default.** Before, all chains started at the same
  point. Give `init = cm$values` for that. `init` also takes a fit of `cond_ecm()` or `cond_gibbs()`; a fit of other data or
  another model is refused.
- `cond_gibbs()` and `cond_setup()` have `thin`, `keep_mean` (means and standard deviations without storing the draws) and
  `progress`. They stop when fewer than 2 draws per chain would be kept.
- New `cond_continue()` runs more sweeps of a fit.
- New `cond_convergence()` with rank-normalized R-hat and effective sample sizes; `summary()` of draws has `pars` and
  `diagnostics = "rank"`. The draws work with `coda::as.mcmc.list()` and `posterior::as_draws()`.
- New tools for your own steps: `add_move()`, `cond_step_mala()`, `cond_gradient()`, `cond_draw_normal()`, `cond_draw_mvn()`,
  `cond_draw_invgamma()`, `cond_draw_invwishart()`, `cond_draw_probit()` and `cond_draw_ald()`. `ctx$memory` keeps values
  from sweep to sweep.
- New `cond_sbc()`: simulation-based calibration of any fit that returns draws, also of `collapse = TRUE`.
- `summary()` of more than about 32,000 draws gave `NA` for the effective sample size. Fixed.
- `cond_geweke()` returns a check with p-values, Holm's correction and effective sample sizes. The column `moment` is now
  `check`. `simulate_from =` takes the prior and the data from another model.
- `coef()`, `summary()`, `vcov()`, the draws and the messages use the labels of the data. When an index is a factor or a
  character vector, or when `cond_model(coords = )` gives labels, an element is `b[item01]` and not `b[1]`. Models with
  integer indexes print as before.
- `cond_model()` keeps the model, the data and the starting values it was given (`cm$source`), and the results of
  `cond_gibbs()` keep the model (`fit$cm`).
- New priors `half_t(df, scale)` for a standard deviation and `half_t_var(df, scale)` for a variance whose square root is
  half-t. They are registered when jaba loads.
- `nobs()` and `BIC()` of a fit with the bifactor reduction count persons. They used to count persons times groups.
- birtRcpp is no longer needed for the tests. Its results are stored in `tests/testthat/fixtures`.
- Wrong estimates fixed: `cond_ecm()` groups persons with the same data (`collapse = TRUE`, the default). Two or more
  scalar coefficients with equal starting values made rows with different covariates look the same, so an LLTM, an item
  covariate model or a latent regression on two 0/1 covariates was fitted to the wrong groups, without a warning. Rows
  are now compared by the data they read. `collapse = FALSE` was not affected.
- `cond_ecm()` stops when a row of data reads more than one element of an integrated or enumerated variable
  (`theta[p1] - theta[p2]`, `mu[k[1:N]]`). Such rows used to be left out of the objective, and the fit said
  `converged = TRUE`. The message names `cond_gibbs()` and jaba.torch. Every fit now counts the rows it uses
  (`fit$rows_used`) and stops when one is missing. Means of an `ordered()` variable read through an enumerated class
  were left out of the M-step in the same way and stayed at their starting values; they are estimated now.
- `cond_ecm()` stops less often at points that are not a maximum. The Newton steps use the absolute curvature with a
  limit on the step, and a gradient step when that fails. `converged = TRUE` also needs a slope of 0, or on a bound no
  gain from moving back into the range; otherwise the fit is `converged = FALSE` with a warning that names the elements.
  Data can still have several maxima, and `converged = TRUE` does not say that the highest one was found.
- `cond_ecm()` measures every parameter without bounds in a unit that comes from the data and the model. Steps, limits and
  stopping rules use it. Fits with `exp(ls)` as a standard deviation, a non-centred random effect (`mu + su * z`),
  flat priors, or a mean of 1000 standard deviations could stop far below the maximum with `converged = TRUE`. In the
  random intercept, factor, Poisson, gamma, Weibull and log-sd models tried, with units from 1e-6 to 1e6,
  the fit now agrees with lme4, lavaan and glm.
- The default start of `cond_ecm()` is no longer a saddle point: loadings and standard deviations of random effects do not start at 0. Poisson, gamma,
  Weibull and negative binomial regressions start from the data too.
- `converged = TRUE` in `cond_ecm()` also needs a check of the marginal objective: no direction that curves upward, and
  almost nothing to gain from a Newton step. When the check fails, the fit goes on from a better point. Slow fits (a
  calendar year as a covariate) take some Newton steps on that objective. The check is skipped for the bifactor reduction.
- `cond_se()` is right for covariates far from 0 (checked against glm and lme4 with x moved by up to 10000 standard
  deviations). It uses Louis' formula where that agrees with the differences, so it took 0.4 seconds and not 12
  for a 2PL with 15 items and 500 persons. Models with `asymmetric_laplace()` get `NA` with a message: the density has a kink.
- An adaptive grid that must move after every few steps no longer uses up `max_iter`: `cond_ecm()` takes Newton steps on the marginal objective
  between the placements, and stops early when 15 nodes per dimension cannot follow a very steep slope.
- `cond_ecm()` finds a scale that goes to 0 for `beta()` and `beta_proportion()` too. A small
  residual standard deviation (1e-9 of the spread of the data) is no longer taken for one.
- The fixed grid of a variable whose prior is estimated moves to the estimate. An `asymmetric_laplace()` random intercept with a
  response in units of 1e4 used to lose its random effect.
- Models with `asymmetric_laplace()`: ECM could stop on the edge of a kink. It now goes on with Newton steps on a rounded
  version of the density, and compares the end points on the exact one. In 100 simulated quantile regressions the log-likelihood was within
  0.001 of quantreg (before, up to 0.7 below). A small regression takes longer, about 0.4 seconds.
- The default start of a nominal response model with ML had all slopes at 0, and ECM could stay there. Fixed.
- `weibull()` gave `-Inf` for a very large shape. Fixed.
- `cond_ecm()` leaves `a = 0` in `a * (theta - b)` with `a >= 0`. There the likelihood does not depend on `b`, so random
  starts stopped 20 to 308 below the maximum with `converged = TRUE`. The slope and the location now move together. All
  12 random starts of a 2PL with 10 items reach the maximum. An item with a negative discrimination has no finite
  maximum with `a >= 0`: `a` goes to 0 and `b` to infinity.
- `cond_ecm()` warns when it reaches `max_iter`, and names the elements that still move. Before, only
  `converged = FALSE` told it. `max_iter` now counts the iterations over all placements of an adaptive grid.
- **Wrong estimates and standard errors fixed**: the results depend less on the unit of the data. A random
  intercept model with a response in units of 1e5 (or 1e-5) could stop at a wrong standard deviation with
  `converged = TRUE`, and `cond_se()` gave wrong values or `NA` for small units. The adaptive grid, the Newton steps and
  the differences of `cond_se()` now use steps relative to the curvature.
- `cond_gibbs()` returned the prior of a coefficient near 1e16 (a response in units of 1e8, a covariate in units of
  1e-8), because the design was lost to rounding. Fixed; `cond_ecm()` had the same error.
- Quadrature with more than 726 nodes gave `NaN` weights. Fixed.
- `cond_se()` and conditional ML give `NA` with a warning for an estimate that runs to infinity (complete separation, an
  item that everyone passes). They used to give a number such as 16271.
- **`logLik()`, `AIC()` and `BIC()` change slightly**: one integrated normal variable with a known mean and standard
  deviation now has 15 nodes placed at the posterior of every person (21 fixed nodes before). With many or steep items
  this is much closer to the exact integral, and faster than a dense fixed grid. When the grid check fails, the fixed
  grid is run too and the better fit is kept. A fixed grid (`adaptive = FALSE`, your own CM steps, a prior that differs
  between persons, `cond_gibbs(collapse = TRUE)`) has 61 nodes by default, and more when a person's posterior is narrow.
  `adaptive = FALSE, n_nodes = 21` gives the old grid.
- New `cond_newton()`: the same objective as `cond_ecm()`, maximized directly by Newton's method (Louis Hessian) or a
  quasi-Newton method. It returns the same kind of fit and is a check of an ECM fit that uses none of its steps.
- `cond_check_grid()` also takes a `cond_ecm()` or `cond_newton()` fit. It gives the objective on a finer grid and how
  far the estimates would move, in standard errors.
- `cond_ecm(analytic = FALSE)` switches off the exact integral of a variable that is normal given the others. The print
  says which variable is integrated exactly.
- The warnings of `cond_ecm()` have classes: `jaba_not_converged`, `jaba_boundary` and `jaba_coarse_grid`. There is a new
  warning when an estimate has no finite maximum (an item everybody solves, under ML).
- `cond_ecm()` starts intercepts and residual standard deviations from the data. The response time models
  tried were 3 to 6 times faster, and data far from 0 no longer need many placements of the grid.
- `cond_ecm()` checks the grid after the fit. It warns when the nodes are more than 1.5 posterior standard deviations
  apart, when a finer grid moves the objective by more than 0.1 (one integrated variable: two finer grids with different
  node positions, which also finds an item that jumps from 0 to 1 between two nodes), and when the standard deviation of
  the integrated variable falls between the nodes of a fixed grid (the objective then grows without limit). `cond_se()`
  gives `NA` when the distance is above 2.
- `cond_ecm(n_nodes = )` takes one number per integrated variable, by name: `c(theta = 21, zeta = 3)`. Before, only the
  first element of a vector was used. A variable that is normal given the other integrated variables (speed given
  ability) gets 3 nodes by default, which is exact and several times faster.
- `cond_ecm()` with an `asymmetric_laplace()` likelihood and a `quadrature()` variable uses a dense fixed grid with the
  grid check. The adaptive grid gave wrong values there, so `adaptive = TRUE` stops.
- `cond_ecm(prior = "map")` with a `dirichlet()` prior with alpha below 1 stops with the reason when a class becomes so
  small that the posterior has no mode. It used to print an objective of `-Inf`.
- `cond_ecm()` gives `converged = FALSE` and a warning when the standard deviation (scale) of a mixture class goes to 0,
  where the objective has no upper limit. It used to end with a mixture of rounding errors. This covers `normal()`,
  `lognormal()`, `student_t()`, `logistic()`, `asymmetric_laplace()`, `shash()`, `weibull()`, `gamma()` and `inv_gamma()`.
- `cond_check_ecm()` also reports the one-sided derivative on a bound, the distance between the nodes, the change on a
  finer grid, the rows that are not used once, the effect of merging persons, and standard deviations that go to 0.
- `cond_check_conditionals()` really checks conditional ML (`cml = `): it compares the conditional likelihood with the
  probabilities of the responses and of the total score under the model. It used to give 0 for every model.
- `cond_gibbs()` finds the same group moves whatever the unit of the data. With data in units of 1e8 it accepted a wrong
  move and the posterior was wrong.
- `cond_gibbs()` warns when the spike of a spike-and-slab prior is so narrow (a variance ratio above 1000) that
  the inclusion indicator rarely changes.
- A linear combination with one element per category was read wrongly inside a vector argument:
  `lw <- X %*% g; z ~ categorical(logit = lw)`, steps of `partial_credit()` from a contrast matrix, class weights or
  `dirichlet()` parameters by regression. The sum ran over all categories, or was recycled. These models gave wrong
  estimates in `cond_ecm()` and `cond_gibbs()`; fit them again.
- `cond_scores()` and `cond_ecm()` name distributions as you write them (`normal()`), not by their internal names, when
  they stop.
- `cond_support()` lists what the engines can compute. `cond_model()` checks a model against the same table and stops,
  with the names of your variables and what to write instead, before anything is computed: `cut()`, `tie()`,
  `loglik()`, `mixture()`, `ar1()`, `random_walk()`, `markov()`, `lkj_corr()`, counts as unknowns.
- New distributions: `weibull()`, `negative_binomial()`, `zero_inflated_poisson()`, `shash()`, `pc_sd()`, `pc_prec()`.
- `|> censor()` works for observed `normal()`, `lognormal()`, `student_t()`, `logistic()`, `exponential()`, `gamma()`,
  `inv_gamma()`, `weibull()` and `beta()` data. A censored row adds the log probability of its tail.
- Rows with a missing response are left out, with a message that gives the count. A missing index or covariate stops.
  `cond_gibbs()` draws the missing values of a covariate that has a distribution.
- A response above the number of categories of `categorical()`, `ordered_logistic()`, `ordered_probit()` or
  `partial_credit()` stops in `cond_model()`. `cond_ecm()` used to return estimates with an objective of `-Inf`.
- An index of 0, or one larger than its variable, stops. Elements that no row reads are named in a message.
- `cond_model()` stops when an observed response has no variation and its standard deviation can go to 0.
- `cond_model()` warns when the elements of an `ordered()` variable have different priors with unknown parameters: the
  density is not divided by the probability of the order. `cond_simulate()` and `cond_geweke()` refuse such a model.
  With known but different priors the simulation now draws given the order; it used to sort the draws.
- `cond_gibbs()` stops, and returns no draws, when a density is `NaN` at the starting values, a draw is not finite, or
  an element never moved.
- `cond_fit()` runs the number of `chains` given to `cond_setup()`; it used to run one chain without a message.
- `nobs()` of a `cond_ecm()` fit without an integrated variable was 0, so `BIC()` was `-Inf`. It is the number of rows.
- With `prior = "ml"`, `df` counts only parameters that the likelihood reads. A hyperparameter of a prior does not count.
- `?cond_model` says how elements held by `fix()` count for the hyperparameters of their prior. They still do.
- A vignette, `vignette("jaba")`: one 2PL model fitted by ECM and by Gibbs sampling, the steps of the fit, a callback
  and the standard methods.
- `cond_ecm()` fits have the standard methods: `coef()`, `vcov()`, `confint()`, `logLik()`, `nobs()`, `AIC()`,
  `BIC()` and `summary()`. `logLik()` is the marginal log-likelihood at the estimate, without the priors, and `df` the
  number of free parameters. This also holds at the posterior mode of `prior = "map"`.
- `cond_gibbs()` returns a `jaba_cond_gibbs` object (still a list). `print()` and `summary()` give posterior
  means, standard deviations, quantiles, the effective sample size (Geyer's initial monotone sequence) and the
  split R-hat of the one chain. `coef()`, `vcov()` and `as.matrix()` work on it.
- `cond_gibbs(chains = )` runs several chains, one after another. `summary()` then splits every chain in two and
  gives the R-hat over all halves (equal to `posterior::rhat_basic(split = TRUE)`), and sums the effective sample
  sizes. `init` can be a list with one set of starting values per chain. A 2-class LCA started from swapped
  labels: R-hat 1.002 from one chain, 8.974 from two.
- `cond_ecm()` warns when a mixture ends with identical classes (every unit has the same class probabilities).
  That is the symmetric point where ECM stops when it starts from equal classes; it used to be reported as
  converged with no message, and now has `converged = FALSE`. `print()` says so too. When only some of the classes
  coincide (two of three, say) it names them. Classes that the model cannot tell apart by design are not reported.
- A Gibbs sweep is faster with the same draws, bit for bit. One thread, time per sweep: 2PL with 200 persons and 10
  items 1.75 times faster, 2000 persons and 20 items 1.18 times, a normal hierarchy 1.62 times, a 2-class LCA 1.66
  times. The group moves evaluate the arguments of the priors once per move, and rewritten expressions are kept.
- Printing a `cond_model()` object shows its variables and graph; it used to print the whole list with the data.
- `?cond_model`, `?cond_ecm` and `?cond_gibbs` have examples.
- The help pages are now rendered from markdown (`code` and links were shown as typed before).
- The package is renamed from jaba.cond to jaba. Load it with `library(jaba)`. The functions and the classes
  keep their names (`cond_model()`, `cond_gibbs()`, `cond_ecm()`, class `jaba_cond`). Messages start with
  `jaba:`, and the options are `jaba.memory_limit_gb`, `jaba.rng` and `jaba.collapse_da` (they were
  `jaba.cond.memory_limit_gb`, ...).
- The version jumps from 0.4.0 to 0.10.0. The package that was called jaba (the RTMB engine, last version
  0.9.3) is now jaba.rtmb, and a requirement such as `jaba (>= 0.10.0)` has to tell the two apart.
- `cond_mermaid()`, `cond_dot()` and `plot()` draw a model as Mermaid text, Graphviz DOT text or a base R plot.

# jaba 0.3.0

這一版以 jaba.cond 的名稱釋出。

下面的 `cond_code()`、`cond_messages()`、`cond_rules()` 現在放在 jaba.code 套件，用法相同。

- **寫出可以跑的程式**：`cond_code(cm, "gibbs")` 或 `cond_code(cm, "ecm")` 把一個模型的 Gibbs 抽樣器或 ECM 寫成純 R 的程式（含 Metropolis 區塊），可以讀、可以改、可以直接跑。`file =` 存成檔案。
- **訊息圖**：`cond_messages(cm)` 給出模型的訊息圖，Gibbs 與 ECM 的程式都從同一組訊息寫出來。圖可以改：`set_message()`、`add_message()`、`drop_message()` 改訊息，`change_node()`、`add_node()` 改節點。改過的圖交給 `cond_code(g)`、`cond_gibbs(g)`、`cond_ecm(g)`。
- **用規則定義演算法**：`cond_rules(g, "gibbs" | "em" | "ecm" | "marginal")` 把演算法寫成圖上每個節點一條規則（抽、取眾數、加總掉）。`set_rule()` 改一個節點的規則，`set_order()` 改順序，`cond_fit(r)` 執行。沒改過的圖配內建規則就交給引擎跑。
- **邊際抽樣的 Gibbs 重寫**：`cond_gibbs(collapse = TRUE)` 每輪從三種動作挑一種：整組的獨立提議（常態近似混 t 分配）、隨機漫步、格點上的資料擴充掃描。掃描讓鏈走得進漏斗形的尾巴（斜率接近 0 的題目的難度）。結果多了 `moves`、`accept_rw`、`accept_da`、`proposal`，可以給 `init`。`cond_check_grid()` 檢查格點夠不夠細。
  - 格點跟著參數走的模型（能力的標準差或共變異數要估、多個積分變數）：每算一次邊際概似就依那組參數重放格點。這類模型不做掃描，改用沿單一參數的切片抽樣補尾巴。每輪比不用 `collapse` 慢 10 到 30 倍。
  - 起點不在眾數時會自己處理：鞍點（NRM）沿往上彎的方向離開，鏡像的眾數取斜率為正的那邊；ECM 把參數放在界上時照樣抽。
  - 階層先驗套在參數區塊上（`b ~ normal(0, sg)`）、尺度被 ECM 送到 0 時會報錯，請改用 `collapse = FALSE`。
- **ECM 離開鞍點**：`cond_ecm(saddle = TRUE)`（預設）。對稱的起點（NRM 的斜率、高階 DINA 的高階斜率從 0 出發）會讓 ECM 停在鞍點卻回報收斂。現在停下來後檢查曲率，是鞍點就走出去再跑，`left_saddle` 記離開幾次。適應式格點、bifactor、參數在界上時不檢查。

# jaba 0.2.0

這一版以 jaba.cond 的名稱釋出。

- **自訂分配**：`cond_distribution("gumbel", c("mu", "beta"), logd = function(x, mu, beta) ...)` 登記之後，模型裡可以寫 `y ~ gumbel(m[g], s, observed = TRUE)` 或 `b ~ gumbel(0, 1, dim = J)`。只收每列一個數、引數都是純量的分配。套件不知道它的形式，所以相關的參數在 Gibbs 用 MH，在 ECM 用數值牛頓法。需要 jaba.ir 的 feat/inv-gamma 分支。
- **邊際抽樣的 Gibbs**：`cond_gibbs(collapse = TRUE)`。能力用和 ECM 相同的格點消去，後驗相同的人合併成一類，參數直接從邊際後驗抽（collapsed Gibbs）。抽的是 `cond_ecm(prior = "map")` 求眾數的那個後驗。先跑 ECM，再算眾數的曲率，之後每次從常態近似一次提議全部參數（MH），只算一次邊際概似，成本看類數，不看人數。每個人的能力回傳事後平均與標準差（`eap`、`psd`）。需要一個 `quadrature()` 變數，參數區塊的元素要彼此獨立。預設關閉。
- **步驟、ctx 與回呼**：`cond_setup()`、`set_step()`、`add_step()`、`cond_fit()`、`cond_callback()`，仿 luz（見上面）。Gibbs 的一次掃描與 ECM 的一輪改成一串有名字的步驟，內建的抽樣與估計結果不變。
- **修正**：ECM 遇到某些節點上機率在數值上是 0 或 1 的式子（例如把互補 log-log 連結寫成 `1 - exp(-exp(eta))`），權重 0 乘上 −Inf 變成 NaN，CM 步不動卻回報收斂。現在這些節點不計入；期望值算不出來時會警告。
- **仿射快速路徑**：線性預測式對積分變數是仿射時，E 步與 CM 步在 C++ 裡展開節點（`R/affine.R`、`src/nodes.cpp`），多類別模型快 3 到 4 倍，二元與常態模型快 2 到 3 倍。
- **多緒**：`cond_threads(n)`。ECM 的核心用 RcppParallel，結果和執行緒數無關。`cond_gibbs(rng = "stream")` 讓 PG 與 probit 擴充變數平行抽，每 4096 列一條 xoshiro256++ 亂數流，種子由 `set.seed()` 決定。
- **概似與梯度一次算完**：PCM、GPCM、TPPCM、NRM 與 GRM（logit、probit）的 Newton 提議（Gibbs）與牛頓 CM 步（ECM），值、梯度、Hessian 走過資料一次就算好（`.score_by`、`.affine_score`），不用逐方向差分。二元與常態模型照舊。
- **多群組的多類別模型**：`theta ~ normal(mu[g], sqrt(s2[g])) |> quadrature()` 現在也能配 `partial_credit()`。適應式格點在事後分配移動太遠時會自動更換。沒給 `init` 時，`cond_ecm()` 用 `cond_start()` 從條件概似得到起始難度。
- **位置的參數擴展**：能力先驗的平均用 `fix()` 固定一個元素時（參照組），ML 先放開它收斂，再平移回來，概似不變。少了這一步，EM 沿整體平移的方向每步只走一點點。
- **多群組的 Gibbs 移動**：整體平移會帶著各群的平均走。和其他群連結弱的群，連同主要由它們作答的題目一起移動，方向在燒入期由作答資訊算出。
- **標準誤**：`cond_se(fit)`，ECM 的 ML 或 MAP 用觀察資訊（數值 Hessian）加 delta 法。`method = "xpd"` 是分數外積。不可識別的元素給 NA。Gibbs 用事後標準差，不需要這個。
- **貝氏 lasso**：`b ~ double_exponential(0, s)`（要 jaba.ir 0.4.2）。ECM 是軟門檻，Gibbs 是 Park 與 Casella 的尺度混合。
- **尖峰與厚板**：`gam ~ bernoulli(pi)` 與 `lam ~ normal(0, sqrt(gam * v1 + (1 - gam) * v0))` 是 SSVS。`gam` 加 `|> enumerate()` 是 EMVS，要從好的起始值（例如 ML）開始，不然會停在全部是尖峰的局部極大。
- **bifactor**：一般因素 `g ~ normal(0, 1, dim = N) |> quadrature()` 加特定因素 `s ~ normal(0, 1, dim = c(N, S)) |> quadrature()` 自動做維度縮減，每人的成本是 S Q^2。
- **Stroud 7**：`cond_ecm(n_nodes = "stroud7")` 給 3 到 6 維的 multi_normal，3 維 27 點。不做適應時偏粗，不是預設。
- **多維 GRM**：multi_normal 的非共軛子宣告（次序反應）在 Gibbs 改用逐單位 MH。
- **探索式 CDM**：二元、加法主效果的 SSVS 版（見 `tests/testthat/test-ecdm.R`）。
- **廣義 EM**：沒有封閉解的 CM 步（次序與名義題目的參數）預設只走一步牛頓（`cond_ecm(cm_steps = 1)`）。PCM、GPCM、GRM、TPPCM 快 7 到 13 倍，收斂到同一個解。
- **觀測資料檢查**：`cond_model()` 擋下超出定義域的觀測值（bernoulli 的 2、poisson 的負數或小數、NA）。截斷常數在兩尾不再下溢。
- **記憶體保護**：ECM 建格點前估計主要陣列大小，超過實體記憶體一半就報錯。`options(jaba.memory_limit_gb = )` 可改，`Inf` 關掉。
- **Gibbs 的 MH 提議**：`cond_gibbs(mh = "newton")`（預設）把共用單位的區塊（一題的 `a` 與 `cc`）合成一組，用燒入期學到的曲率一次提議整組。每 5 次掃描有一次改用隨機漫步。`mh = "rw"` 回到逐元素隨機漫步。
- **群移動**：`cond_gibbs(moves = TRUE)`（預設）自動找出讓概似不變的平移、縮放與剪切（`theta + d` 配切點 `+ a d`，`theta * k` 配 `a / k`，`zeta + d theta` 配 `rho - d`），沿著軌道用切片抽樣。`cond_check_mixing()` 用完整的對數聯合密度檢查這兩種步驟。GRM、PCM、GPCM、NRM、TPPCM 的 ESS／秒明顯提高（數字見 lab-log E43）。共軛的 2PL 只提高一點（每秒 55 → 64）。
- **式子的 C++ 求值**（`R/expr.R`、`src/expr.cpp`）：宣告的式子第一次用到時編譯，索引只算一次，之後求值、算概似、加總在一個多緒的 C++ 迴圈做完。每個式子先抽幾列和逐列求值比對，不一致就改走逐列求值。經過類別變數的索引與不認得的函數照舊走 R。Gibbs（N = 1000，J = 8，3000 次掃描，4 執行緒）：GRM 37.8 → 10.0 秒，TPPCM 48.7 → 13.0，NRM 222.8 → 10.4，2PL（J = 10）12.2 → 4.9。
- **亂數**：`cond_gibbs(rng = "stream")` 成為預設，PG 與 probit 擴充變數多緒抽，結果和執行緒數無關。`rng = "r"` 用 R 的亂數，單緒。
- **修正**：`X %*% b` 與 `inprod()` 以前把所有列加總成一個數，平均是錯的。
- **聯合 CM 步**：同一題的斜率與截距走一步聯合牛頓。NRM 的 ML 從 5.9 秒降到 1.1 秒（N = 1000，J = 8），和 TPPCM 同速。
- **非對稱 Laplace**：`asymmetric_laplace()` 的概似在 Gibbs 用常態混合（Kozumi 與 Kobayashi，2011），平均的區塊是共軛的。ECM 會警告：密度有折點，積分不準。
- **測過的 RT 與其他模型**（`tests/testthat/test-rt.R`）：聯合 RT-IRT（null、latreg、cross）、testlet、條件相依、右設限、MNLFA、rank-1 TPPCM、LNIRT。右設限寫成 `one ~ bernoulli(probit = (mu - lim) / s)`，rank-1 寫成 `disc = al[item] * g[1:L]`。
- **多變量常態抽樣**：`mvn_draw` 改用 libjaba 的 `rmvn_prec`，一次呼叫抽所有單位，抽樣和舊版相同，CFA 的 Gibbs 快 4.6 倍。
