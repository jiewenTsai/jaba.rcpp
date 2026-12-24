# jaba 0.10.0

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
- New `cond_fit_indices()`: DIC, WAIC and LOO for draws of `cond_gibbs()`, and `logLik`, `AIC` and `BIC` for
  `cond_ecm()` fits, with priors too. The latent variables are integrated out for every draw, so models with different
  latent variables can be compared; `type = "conditional"` uses the drawn values. `anova()` compares several
  draws, and `loo::loo()` and `loo::waic()` work on them.
- New `cond_marginal_loglik()`: the log-likelihood of every person for every draw, with the latent variables integrated out.
- New `cond_reliability()`: the reliability of the person estimates, one value per latent variable.
- New `cond_person_fit()`: person fit of the response times, from draws or from a `cond_ecm()` fit.
- New `cond_preknowledge()`: is a person faster or better on a set of items that may have been known before the test?
- `cond_scores()` works with several latent variables and with draws of `cond_gibbs()`, and has a column `unit` with the
  number or the label of the person. **The default is now `"eap"`**, it was `"wle"`; write `cond_scores(fit, "wle")`
  for the old scores.
- New `anova()` for `cond_ecm()` fits: `logLik`, `AIC`, `BIC` and the likelihood ratio test. Fits with `prior = "map"`
  get `AIC` and `BIC` but no test. Fits of different data stop.
- New `cond_score_test()`: do parameters change along a variable of the persons (differential item functioning)? One fit
  is enough. `by = "item"` tests each item. Needs the package strucchange.
- New `cond_lm_test()`: is a term needed that the model does not have, `add = y ~ delta[item] * z[person]`? The larger
  model is not fitted. `add = lt ~ delta[item] * y` is the test of conditional independence of responses and times.
- New `cond_derived()`: functions of the parameters with standard errors (delta method) or from every posterior draw.
- `sandwich::estfun()` and `sandwich::bread()` work for `cond_ecm()` fits with `prior = "ml"`.
- `cond_se()` has the methods `"auto"` (new default, much faster), `"louis"`, `"hessian"` (the old default), `"xpd"` and
  `"sandwich"`. The numbers change in the third or a later digit. With `asymmetric_laplace()` data the standard errors are `NA`
  with a warning, because the log-likelihood has no second derivative; the old numbers were not usable.
- **`confint()` and `summary()` of a `cond_ecm()` fit give other limits** for positive and bounded parameters: the
  interval is computed on the log or logit scale and stays inside the range. `confint(scale = "natural")` gives the old
  one. `summary()` also has `z` and `p`, and `pars` and `method`.
- **`cond_check_ecm()` returns a table** with `check`, `worst`, `limit`, `passed` and `detail`, and fits again from
  `n_start = 3` random starting values. `x$gradient` and the other names still give the value; `unlist(x)` does not.
- Response times: `cond_data()` turns a wide or a long data frame into the data of a model. It checks the coding, the unit
  of the times and the covariates, and its messages say what to write instead. Missing cells are left out one by one.
- `rt_model()` writes five models for responses and response times (`"irt"`, `"null"`, `"latreg"`, `"latent"`, `"cross"`), as
  1PL or 2PL, with covariates, a fixed speed variance or a quantile. The result is ordinary model code. `rt_priors()` sets
  the priors: proper by default, `"flat"` for one of them, or `"julia"` for those of ExtendedRtIrtModeling.jl.
- `cond_equations()` writes any model as equations, in Unicode or in LaTeX, before or after a fit.
- `cond_simulate()` also takes a model that is not compiled, a design from `rt_design()` and true values (`at = `). The
  result keeps the true values, and `cond_recovery()` compares a fit with them. `cond_simstudy()` repeats this.
- `cond_fit_set()` fits one model for several values of a constant, such as quantile levels, with `coef()`, `summary()` and
  `plot()` for the set.
- `as.data.frame(summary(fit), wide = TRUE)` has one row per item. Tables print as tables in knitr documents.
- `plot()` of a fit shows the estimates with intervals, or the trace.
- New vignette "Responses and response times", a tutorial in Traditional Chinese (`inst/tutorial/jaba_rt.qmd`) and six
  examples (`inst/examples/rt_*.R`). Three of them are compared with published results on the data of LNIRT.
- `cond_support()` lists `half_t()` and `half_t_var()`.
- New `cond_vi()`: variational inference for models with normal, logit, probit, binomial and lognormal rows. A
  `quadrature()` variable keeps the shape of its distribution on the grid, all other blocks are normal or gamma-type
  factors. The lower bound rises in every sweep, and a fall is reported. `cond_check_vi()` runs other starts and compares
  the bound. Its standard deviations are too small, and the print says so. `cond_scores()` accepts the fit.
- New `cond_sampler()` and `cond_em()`: run the steps of your own algorithm, without a model declaration. A step is a
  function of `ctx`, as in `cond_gibbs(steps = )`. `cond_sampler()` returns the draws like `cond_gibbs()`. `cond_em()`
  accelerates the iterations, checks that the log-likelihood does not fall, and gives standard errors, AIC and BIC.
- New building blocks for your own EM algorithm: `cond_nodes()`, `cond_node_weights()`, `cond_expected_pg()`,
  `cond_artificial_data()` and `cond_item_step()`.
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
  Of 30 random starts of one simulated 3PL, 7 used to stop too early; now all 30 reach the same maximum. Other data can
  still have several maxima, and `converged = TRUE` does not say that the highest one was found.
- `cond_ecm()` leaves `a = 0` in `a * (theta - b)` with `a >= 0`. There the likelihood does not depend on `b`, so random
  starts stopped 20 to 308 below the maximum with `converged = TRUE`. The slope and the location now move together. All
  12 random starts of a 2PL with 10 items reach the maximum. An item with a negative discrimination has no finite
  maximum with `a >= 0`: `a` goes to 0 and `b` to infinity.
- `cond_ecm()` warns when it reaches `max_iter`, and names the elements that still move. Before, only
  `converged = FALSE` told it. `max_iter` now counts the iterations over all placements of an adaptive grid.
- **Wrong estimates and standard errors fixed**: the results no longer depend on the unit of the data. A random
  intercept model with a response in units of 1e5 (or 1e-5) could stop at a wrong standard deviation with
  `converged = TRUE`, and `cond_se()` gave wrong values or `NA` for small units. The adaptive grid, the Newton steps and
  the differences of `cond_se()` now use steps relative to the curvature. Estimates agree with lme4 from 1e-6 to 1e6.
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
