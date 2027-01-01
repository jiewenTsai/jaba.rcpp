# jaba 0.12.0

- `gibbs()` stops for counts above 2147483647, which it drew wrongly.
- The elements of a matrix are named by row and column: `k[2,3]`, not `k[7]`. **Change code that picks elements by the old names.**
- `confint()` of a `gibbs()` fit gives quantiles of the draws, not a normal interval, and takes the name of a variable.
- `plot(fit)` said that a variable was drawn exactly when it was drawn with Metropolis-Hastings.
- `ecm()` starts the classes of a latent class model where pyjaba does. With the old start it stopped at a lower maximum in 3 of 12
  simulated data sets with 5 classes.
- `plot(fit)` says what `ecm()` and `gibbs()` did with each variable.
- When `ecm()` would need too much memory, the message says what to do: fewer points with `integral = quadrature(5)`, or
  `gibbs()` without `integrate_out()`. It used to recommend a setting that `fit()` does not take.
## New

- `ecm()` and `gibbs()` are methods for `fit()` of jaba.graph: `fit(jaba_graph(model, data) |> integrate_out(theta), ecm())`.
- `strucchange::sctest()`, `sandwich::estfun()` and `sandwich::sandwich()` work on `fit(g, ecm("ml"))`: tests of parameter
  invariance (DIF) from one fit. See `inst/examples/score_test.R`.
- `inst/examples/rt_models.R` has five complete models of responses and response times to copy.
- `gibbs(draw_step = list(b = f))`: your own draw of a variable, as `m_step` in `ecm()`. See `?gibbs` and
  `inst/examples/draw_step.R`.
- The functions in `m_step` and `draw_step` can be compiled with Rcpp, and can call `target()` from C++. In an `m_step`, changing
  `x` in place in C++ used to change the state of the fit; the arguments are copies now.

## Changes that need your attention

- The package exports only `ecm()` and `gibbs()`. Write `fit(jaba_graph(model, data) |> integrate_out(theta), ecm())` or
  `gibbs()` in place of `cond_ecm(cond_model(model, data))` and `cond_gibbs()`. The other settings go in `control = list()`. All
  functions that start with `cond_` are gone from the interface.
- In their place:

  | Before | Now |
  |---|---|
  | `cond_plan()` | `f$plan`, `cut_from()` |
  | `cond_se()` | `vcov(f, method = )`, `confint()`, `summary()` |
  | `cond_scores()` (posterior mean), `cond_reliability()`, `cond_person_fit()` | `predict(f, type = "theta")`, `reliability()`, `person_fit()` |
  | `cond_fit_indices()`, `cond_marginal_loglik()` | `logLik()`, `AIC()`, `BIC()`, `loo::loo()`, `loo::waic()` |
  | `cond_convergence()` | `summary(s, diagnostics = "rank")`, or the package posterior |
  | `cond_score_test()` | `strucchange::sctest()` |
  | `cond_lm_test()` | `anova()` of two fits |
  | `cond_data()`, `rt_design()` | `jaba_data()`, `expand.grid()` |
  | `cond_support()` | `?ecm` |
  | `cond_threads()` | `RcppParallel::setThreadOptions()` |
  | `cond_mermaid()`, `cond_dot()`, `cond_graph()` | `jaba.graph::ir_mermaid()`, `ir_dot()`, `print(g)` |
  | `cond_recovery()`, `cond_simstudy()`, `cond_sbc()` | `simulate()`, the package SimDesign |
  | `rt_model()`, `rt_priors()` | the models in `inst/examples/rt_models.R` |

- In place of others: `simulate(jaba_graph(model, design), at = )` for `cond_simulate()`, `confint(f, "r")` for a line `r <- ...` of
  the model for `cond_derived()`, `predict(f, type = "theta", method = "wle")` (also `"jeffreys"`, `"map"`) for `cond_scores()`,
  `gibbs(init = f)` for `cond_continue()`, and `jaba.graph::register_distribution()` for `cond_distribution()`.
- New argument names: `init` for `start`, and `quadrature(n_points = )`. A former name stops and says the present one.
- `ecm(m_step = list(b = f))`: your own M step for a variable. See `?ecm` and `inst/examples/m_step.R`.
- `ecm()` starts the classes of a latent class or mixture model apart. It used to stop at once, where all classes are equal.
- Without a replacement: callbacks, `cond_newton()`, `cond_fit_set()`, `cond_preknowledge()`,
  `cond_equations()` (now `jw.tutor::model_equations()`), DIC, and `joint` and `marginalize` of `cond_plan()`.
- `ess` and `rhat` of `summary()` are computed by the package posterior. `rhat` is the same. `ess` differs by 1 to 3% in chains of a
  few hundred draws, sometimes more. The quadrature nodes come from statmod; estimates change by rounding only (below 1e-7).

- `cond_cavi()` and `cond_check_cavi()` are removed. Variational inference is in the package jaba.torch. In jaba, use
  `gibbs()` for the posterior and `ecm()` for a fast estimate.
- `ecm()` stops for a variable marked `variational()`. It used `laplace()` in its place without
  saying so. Write `quadrature()` or `laplace()`. `gibbs()` draws the variable, as before.

## Fixes that change numbers

- `order_steps()` accepted a step between `(augment)` and a `curve` block that reads its variables, and the draws were then wrong.
- `cond_continue()` after `fit(graph, gibbs())` appended draws that were not aligned to draws that were. All draws are aligned again.
- `cond_geweke()` uses 500 starts from the prior instead of 50. With 50 it could fail a correct sampler that moves slowly.
- A `dirichlet()` vector read by `categorical()` in a changed form, such as `categorical(pmax(p, 0.2))`, now always stops.
  jaba compared the two at one random vector, so with some seeds it took the form for `p` itself and gave a posterior that
  is too narrow, without a message. Only `p`, `p[row, ]` and `ifelse()` between such rows are accepted.
- The group moves of `cond_gibbs()` leave out the likelihood only when the model formula shows that the move cannot change
  it. Before, this was decided by trying numbers. Otherwise the likelihood is part of the acceptance rule, so the draws are right
  for every formula. The usual models give the same draws as before. `add_move()` works in the same way.
- A function of your own with an `ifelse()` whose condition is one parameter for all rows, inside another function that it
  calls, or after a variable was given a second value (`z <- x; z <- k`), could use the value of the first row for every row,
  without a message. The condition is now followed through the calls, and such a function is computed row by row.
- `cond_ecm()` with `laplace()`: when the data show only a weak curve, the objective can have two maxima, one with an SD above
  0 and one with an SD of 0 (a straight line). ECM stopped at the first one, also when the second was higher, without a
  message. Now it also runs from 0 and keeps the higher one.
- `cond_ecm()` with one `quadrature()` variable: a slope without a finite maximum could stop on a ripple of the grid, and
  the fit said nothing. When a response jumps from 0 to 1 between nodes, the fit now makes the slope larger on a dense grid.
  If the objective does not go down, the usual warning "there is no maximum inside the range" names the slope, and it has
  no standard error. The estimates are the same as before. Models with two or more integrated variables are not checked.
  If this check cannot be done, a message says so and gives the reason.
- `cond_ecm()` compared the signs of the coefficients of a `quadrature()` variable only at the starting values. In small data
  sets the best start could lead to the lower of two maxima, without a message. Now ECM also runs from the other signs
  that start less than 4 below the best one (two at most), and from a start with all these coefficients at 0 when that is
  as close, and keeps the highest result.

- `cond_simulate(model, design)` works for models that read a whole row, such as `cp[item, ]`. It stopped with an error.

## Speed

- `cond_ecm()` finishes for models in which a person variable has no `quadrature()` or `laplace()` mark and there are
  many persons. It is then estimated like a parameter, and when hundreds of elements moved slowly together the fit took a
  Newton step that needs millions of evaluations. A 2PL model with 2,000 persons and 20 items did not finish; it takes
  about 5 seconds now. The step is still taken for up to 22 elements. Fits in which more elements moved together can
  change within the convergence tolerance.
- `cond_model()` is faster with jaba.graph 0.7.1. `bench/speed.R` measures time and memory of usual models and compares two
  versions.

# jaba 0.11.0

Needs jaba.graph 0.7.0 or later.

## Changes that need your attention

- **Elements held by `fix()` no longer count as data for the parameters of their prior.** In
  `b ~ normal(mu, s, dim = J) |> fix(anchors)` only the free elements of `b` inform `mu` and `s` now. The results of
  `cond_gibbs()`, and of `cond_ecm()` with `prior = "map"`, change for models with anchors and an unknown parameter in
  that prior. Write `fix(anchors, as_data = TRUE)` to get the old results. Every fit prints which of the two was used.
  With known numbers in the prior the estimates stay the same, and the log posterior changes by a constant.
- `fix(as_data = TRUE)` also counts the fixed values in `cond_ecm(prior = "ml")`, `logLik()`, `AIC()` and `BIC()`;
  `cond_score_test()` and `estfun()` stop for such a model, because these data belong to no person.
- With few free elements the SD of their prior can go to 0 in `cond_ecm(prior = "map")`, because the fixed values no
  longer hold it. The fit says so. Use `cond_gibbs()`, or `as_data = TRUE`.
- A variable with all its elements fixed has no block in `cond_plan()`. It keeps its name in `coef()`, `summary()`,
  `cond_derived()` and in the draws, where its columns are constant. `plot()` and `cond_mermaid()` of a model draw it as
  a node marked `fixed`, and give the number of fixed elements of the other variables.
- `fix()` works for some elements of a row of `multi_normal()`, and for variances and SDs in `cond_cavi()`.
- **`logLik()`, `AIC()` and `BIC()` change slightly**: one integrated normal variable with a known mean and standard
  deviation now has 15 nodes placed at the posterior of every person (21 fixed nodes before). With many or steep items
  this is much closer to the exact integral. When the grid check fails, the fixed grid is run too and the better fit is
  kept. A fixed grid (`adaptive = FALSE`, your own CM steps, a prior that differs between persons,
  `cond_gibbs(collapse = TRUE)`) has 61 nodes by default, and more when a person's posterior is narrow.
  `adaptive = FALSE, n_nodes = 21` gives the old grid.
- **`cond_scores()` gives posterior means by default** (`"eap"`, it was `"wle"`); write `cond_scores(fit, "wle")` for the
  old scores. It has a new first column `unit` with the number or the label of the person.
- **`cond_gibbs(chains = )` starts the chains at different random points.** Give `init = cm$values` to start all of them at
  the values of the model, as before.
- The draws of `cond_gibbs()` are not the same numbers as before for item response models, regression coefficients in the
  mean of a latent variable, inverse gamma scales and `asymmetric_laplace()` priors: new steps draw them.
  `mh = "rw"` leaves these steps out. Models with Metropolis steps, and a vector that is read as a sum and has an unknown
  SD, give other draws too.
- **`confint()` and `summary()` of a `cond_ecm()` fit give other limits** for positive and bounded parameters: the
  interval is computed on the log or logit scale and stays inside the range. `confint(scale = "natural")` gives the old one.
- `cond_se()` has the methods `"auto"` (new default, much faster), `"louis"`, `"hessian"` (the old default), `"xpd"` and
  `"sandwich"`. The numbers change in the third or a later digit. With `asymmetric_laplace()` data the standard errors are
  `NA` with a warning, because the log-likelihood has no second derivative; the old numbers were not usable.
- **`cond_check_ecm()` and `cond_geweke()` return a table** of checks with the column `passed`. `cond_check_ecm()` also fits
  again from `n_start = 3` random starting values. `x$gradient` and the other names still give the value; `unlist(x)`
  does not. `cond_geweke()` has p-values with Holm's correction and effective sample sizes, and its column `moment` is
  now `check`. `cond_check_ecm()` stops when it gets a model in place of a fit; it used to return zeros.
- `max_iter` of `cond_ecm()` counts the iterations over all placements of an adaptive grid.

## Wrong results that are repaired

Fit these models again.

- `cond_ecm()` groups persons with the same data (`collapse = TRUE`, the default). Two or more scalar coefficients with
  equal starting values made rows with different covariates look the same, so an LLTM, an item covariate model or a
  latent regression on two 0/1 covariates was fitted to the wrong groups, without a warning. `collapse = FALSE` was not
  affected.
- A latent variable or a class inside the thresholds or the discrimination of an ordinal response
  (`partial_credit(0, k[item, ] - theta[person])`, `k[z[person], ]`, `disc = a[z[person]]`) was held at its starting
  value in `cond_ecm()`, so mixture graded response and mixture partial credit models were wrong. `max()` and `min()` with
  several arguments (DINO, noncompensatory models) gave one number for all rows and nodes. `categorical(logit = )` with
  a function of theta that bends below 0 (`abs()`, `pmax()`) was taken for a straight line.
- A predictor that bends far from 0 (`min(theta - b, 1.5)`, `ifelse(theta > 1.2, 1.2, theta)`) was taken for a straight
  line. The planner now reads the expression itself.
- A kink in an integrated variable (`min(t1 - b1, t2 - b2)`, `max()`, `abs()`) and `asymmetric_laplace()` data that read a
  `quadrature()` variable use a dense fixed grid with a check. The adaptive grid gave a wrong log-likelihood.
- The means of an `ordered()` variable read through an enumerated class (a mixture with ordered means) stayed at their
  starting values. They are estimated now.
- `cond_ecm()` stops when a row of data reads more than one element of an integrated or enumerated variable
  (`theta[p1] - theta[p2]`, `mu[k[1:N]]`). Such rows were left out of the objective, and the fit said
  `converged = TRUE`. Every fit now counts the rows it uses (`fit$rows_used`).
- `cond_ecm()` stops for a likelihood that jumps in an integrated variable (`step(theta - b)`, `theta > b`) and for
  `b ~ uniform(-s, s)` with an unknown `s`. The message says what to write. An `ifelse()` without a jump works.
- Models with a response or a covariate in very small or very large units: `cond_ecm()` could stop far below the maximum
  with `converged = TRUE` (a random intercept model with a response in units of 1e5). It now measures every parameter
  without bounds in a unit that comes from the data and the model, and so do `cond_se()` and the Metropolis steps of
  `cond_gibbs()`, whose coefficients could stay at their starting values (a covariate in units of 1e8). In the models
  tried, the fits agree with lme4, lavaan and glm for units from 1e-6 to 1e6.
- `cond_se()` was wrong for covariates far from 0 (a calendar year). It agrees with glm and lme4 for `x` moved by up to
  10000 standard deviations.
- A linear combination with one element per category was read wrongly inside a vector argument:
  `lw <- X %*% g; z ~ categorical(logit = lw)`, steps of `partial_credit()` from a contrast matrix, class weights or
  `dirichlet()` parameters by regression. The sum ran over all categories, or was recycled.
- `quadrature(points = )` in the model was ignored. It now sets the number of nodes of `cond_ecm()`; `n_nodes` goes first.
  `cond_ecm(n_nodes = )` used only the first element of a vector. It takes one number per integrated variable, by name:
  `c(theta = 21, zeta = 3)`.
- `cond_ecm()` could stop at a much lower maximum with `converged = TRUE` when a coefficient of a `quadrature()` variable
  may be negative and other slopes are held above 0: `xi + lam * theta[person]` for log times next to logit rows with
  `a ~ lognormal(0, 0.5)`, with a negative `lam`. The start had the wrong sign. `cond_ecm()`, `cond_newton()` and
  `cond_fit()` now compare the objective for the two signs of every such coefficient, and for pairs of coefficients, and
  start from the highest. Several maxima remain possible: `cond_check_ecm()` tries other starts.
- With `laplace()` and an SD that ends at 0, the unknown mean of the vector (`u ~ normal(m * z, s, dim = G)`) stopped a
  little before the maximum, and all standard errors were `NA`. Both are right now.
- With `laplace()` and a `quadrature()` variable whose best SD is 0, `cond_ecm()` was slow, and often stopped with
  `converged = FALSE`, at the maximum or far below it. The objective was not precise when this SD was small, and the nodes
  lost the variable after one step. Both are repaired. The SD that the fit gives is a small number, not exactly 0, and the
  objective there is about 0.00001 below its limit at 0.
- Bounds with one value for each element (`lower = lo`) stopped `cond_ecm()` with an unclear error. They hold for each
  element in every step, in `cond_se()` and in conditional ML.
- `nobs()` counts persons, also with the bifactor reduction, and the rows of the data when no variable is integrated.
  `BIC()` was wrong or `-Inf` in these cases. With `prior = "ml"`, `df` counts only parameters that the likelihood reads.
- `summary()` of more than about 32,000 draws gave `NA` for the effective sample size.
- `cond_fit()` runs the number of `chains` given to `cond_setup()`; it used to run one chain without a message.
- `cond_check_conditionals()` really checks conditional ML (`cml = `). It used to give 0 for every model.
- A parameter inside a function that is flat somewhere (`pmin(a, 1)`, `pmax(s, 0.6)`, `tanh(a)`) could stay at its
  starting value, or be sampled wrongly by `cond_gibbs()`, when the start was on the flat part. What depends on what is now
  read from the expression, not tried at one point. The same holds for a function of your own that mixes rows (`max(x, 1)`).
- A slope written as `a^3`, `a * a * a` or a product of several slopes stopped far from the maximum or gave a false warning
  that there is no maximum.
- `cond_se()`, `summary()` and `confint()` gave a wrong standard error when the estimate lies on a bend of a parameter
  (a slope `pmin(a, 1)` with `a` at exactly 1). There is no second derivative, so the element gets `NA` with a warning,
  and the other standard errors take it as known. `cond_gibbs()` gives the posterior standard deviation. The bend can also
  be in a function that your own function calls, or in `approx()`, `sort()` or `sqrt((a - 1)^2)`.
- `cond_score_test()`, `cond_lm_test()`, `estfun()` and `bread()` gave wrong results without a message when an estimate
  lies on such a bend: the scores of the parameter do not add up to 0. They leave the parameter out, with a warning.
  `cond_score_test()` stops when `pars` asks for it, and `cond_lm_test()` stops when the null value of a new parameter lies
  on a bend.
- The standard error of a small SD of a random effect with a normal response, written as `u1 ~ normal(0, s1, dim = N)`,
  was `NA` with the message that the estimate goes to infinity, or several percent off. It now agrees with the exact
  normal likelihood. When the objective is almost flat down to 0 the message says that.
- `cond_ecm(prior = "ml")` no longer warns about hyperparameters that the likelihood does not read (`vb` in
  `b ~ normal(mb, sqrt(vb))`). `print()` lists them; they stay at their starting values. The same holds for elements whose
  factor in the data is 0 in every row: loadings switched off by a Q-matrix of 0 and 1 (`q1[item] * a1[item] * theta1[person]`),
  or a coefficient of a covariate that is always 0. They were counted in `df`, so `AIC()` and `BIC()` were too high. This is
  decided for each element, so the loadings can also be in one matrix (`Q[item, 1] * A[item, 1] * theta1[person]`, or
  `sum(Q[item, 1:2] * A[item, 1:2] * theta[person, 1:2])`), the column can be a class (`A[item, z[person]] * Q[item, z[person]]`
  with `z` marked `enumerate()`), and the coefficients can be in one vector (`X %*% beta`).
- `ifelse()` whose condition is one estimated number for all rows (`ifelse(k > 0.7, k + b * x, 0.5)`) could give every row the
  value of the first row, in `cond_ecm()` and `cond_gibbs()`. The estimates and `logLik()` were then wrong without a message.
  The same holds for a function of your own with such an `ifelse()`.
- `sum(ifelse(k > 0.7, b[1:2] * X[i, 1:2], 0))` with one condition per row added up all rows, so the estimates and `logLik()`
  of `cond_ecm()` and the draws of `cond_gibbs()` were wrong without a message. As in R, such an `ifelse()` gives only the first
  element of the slice. `cond_model()` now warns about it, also when the condition is data: to switch the whole sum write
  `ifelse(k > 0.7, sum(b[1:2] * X[i, 1:2]), 0)`.
- Random effects with a covariance matrix (`u ~ multi_normal(mu, cov = Phi, dim = N) |> quadrature()`) with `prior = "ml"`:
  when the estimate of `Phi` is singular or nearly so (a correlation of 1 or -1, or a variance of 0), `cond_se()` could give
  `NA` for a mean in `mu`, or standard errors that were a few percent off, and `cond_ecm()` could stop a little too early, or
  stop with an error from `chol()` in three dimensions. The estimates and standard errors now agree with the exact normal
  likelihood, and the fit says that the matrix is singular. A variance that is almost 0 has no standard error, and `cond_se()`
  says why.
- A power of data (`w^g`) in a predictor stopped `cond_ecm()` with an unclear error. It works now.
- An SD of a `quadrature()` variable that ends at 0 gets the same messages for both ways to write the model,
  `u ~ normal(0, s1, dim = N)` and `s1 * u[group]`, also in a model with `laplace()`, for all kinds of rows except
  `asymmetric_laplace()` and `double_exponential()`. The fit says that the estimate is 0 or on the limit of its range, and
  there is no standard error. For Poisson, gamma, `student_t()` and probit rows the first way gave no message and a standard
  error many times the estimate.
- `estfun()`, `bread()` and `cond_score_test()` leave out an SD at 0, an element on the limit of its range, and the part of a
  singular covariance matrix that is 0. Their scores are 0 for everyone, which could make the p-value of the whole test much too
  small, or stop the test.
- `cond_score_test()` said that the scores do not add up to 0 for small samples in which the slope of an item has no finite
  estimate. The warning now names the item parameters whose scores are almost perfectly correlated.
- A scale that starts on the flat side of `pmax(s, 20)` starts from the size of the data. When a parameter ends where it
  has no effect, the fit says so; it used to say that there is no maximum. `cond_ecm()` first looks for a higher point on the
  other side of the bend, one element at a time.
- `anova()` stops when the values held by `fix(as_data = TRUE)` are not the same in all fits.

## Smooth curves

- A smooth curve of a covariate (age, time, position) on a response, an ability or a speed. `smooth_basis()` in jaba.graph
  makes the data, the model has four lines for the curve, and `smooth_curve(fit, basis)` gives the curve with its band,
  for `cond_ecm()` and `cond_gibbs()` fits. How much the curve bends is learned from the data. See
  `inst/examples/smooth_curve.R`.
- `cond_ecm()` accepts `|> laplace()` for a vector with a normal prior that normal, logit or probit rows read as a sum
  (`wiggle %*% w`). The vector is integrated out before the other parameters are estimated. `coef()`, `vcov()` and
  `summary()` list it last. An SD whose mode is 0 ends at exactly 0. An effect per person or group works too:
  `u ~ normal(0, u_sd, dim = N) |> laplace()`, read as `u[person]`; it is slow for more than a few hundred persons.
- With `laplace()` the end point of `cond_ecm()` is the maximum of the objective it prints. Earlier builds of 0.11.0 left
  the derivative of the determinant out of some steps and still said `converged = TRUE`: logit or probit rows that read
  the vector and a `quadrature()` variable (raters in a 2PL), the vector in the mean of a `quadrature()` variable that
  logit, probit, ordinal or Poisson rows read, and an unknown mean in the prior of the vector. In small examples the
  slopes were off by 0.1 to 0.4 standard errors, and `cond_se()` by about 3 percent. Fit these models again. Most of them
  also need fewer steps now.
- After such a fit the printed objective is tested by differences. When a Newton step could add more than 0.001 and ECM
  cannot get there, the fit has `converged = FALSE` and a warning. On a grid that is too coarse the warning asks for more
  `n_nodes`.
- `cond_se()` works for a model with `laplace()` and coefficients with a `multi_normal()` prior; it stopped with an error.
- `cond_gibbs()` draws a vector that is read as a sum together with its SD, which mixes much better.
- `cond_ecm()` warns when such a vector and its SD are estimated together without `laplace()`, and gives
  `converged = FALSE` when the SD of a normal vector (`b ~ normal(0, sg, dim = J)`) goes to 0. The joint density has no upper
  limit there, so that is not an estimate.

## Responses and response times

- `cond_data()` turns a wide or a long data frame into the data of a model. It checks the coding, the unit of the times
  and the covariates, and its messages say what to write instead. Missing cells are left out one by one.
- `rt_model()` writes five models for responses and response times (`"irt"`, `"null"`, `"latreg"`, `"latent"`, `"cross"`), as
  1PL or 2PL, with covariates, a fixed speed variance or a quantile. The result is ordinary model code. `rt_priors()`
  sets the priors: proper by default, `"flat"` for one of them, or `"julia"` for those of ExtendedRtIrtModeling.jl.
  With few persons that differ little in speed the posterior mode of the speed variance can be 0. The warning says which
  `rt_priors()` avoid this.
- `cond_person_fit()`: person fit of the response times, from draws or from a `cond_ecm()` fit.
- `cond_preknowledge()`: is a person faster or better on a set of items that may have been known before the test?
- Six examples (`inst/examples/rt_*.R`). Three of them are compared with published results on the data of LNIRT. Tutorials,
  in English and in Chinese, are in the package jw.tutor.

## Persons, model comparison and tests

- `cond_scores()` works with several latent variables, with draws of `cond_gibbs()` and with `cond_cavi()` fits.
  `cond_reliability()` gives the reliability of the posterior means, one value per latent variable.
- `cond_fit_indices()`: DIC, WAIC and LOO for draws of `cond_gibbs()`, and `logLik`, `AIC` and `BIC` for `cond_ecm()` fits,
  with priors too. The latent variables are integrated out for every draw, so models with different latent variables can
  be compared, also the quantile models of `rt_model()`; `type = "conditional"` uses the drawn values. `anova()` compares
  several draws, and `loo::loo()` and `loo::waic()` work on them. `cond_marginal_loglik()` gives the log-likelihood of
  every person for every draw.
- `anova()` for `cond_ecm()` fits: `logLik`, `AIC`, `BIC` and the likelihood ratio test. Fits with `prior = "map"` get `AIC`
  and `BIC` but no test. Fits of different data stop.
- `cond_score_test()`: do parameters change along a variable of the persons (differential item functioning)? One fit is
  enough. `by = "item"` tests each item. Persons with the same value of the variable are taken together, so their order
  makes no difference. Needs the package strucchange.
- `cond_lm_test()`: is a term needed that the model does not have, `add = y ~ delta[item] * z[person]`? The larger model
  is not fitted. `add = lt ~ delta[item] * y` is the test of conditional independence of responses and times. The
  expected information (the default, by simulation) keeps the size of the test in small samples;
  `information = "observed"` rejects too often there.
- `cond_derived()`: functions of the parameters with standard errors (delta method) or from every posterior draw.
- `sandwich::estfun()` and `sandwich::bread()` work for `cond_ecm()` fits with `prior = "ml"`.

## Gibbs sampling

- Item response models mix better. A new step proposes the slope and the difficulty (or intercept) of an item together.
  Items that nearly everybody solves used to get few effective draws. `cond_plan()` adds the step by itself,
  `cond_plan(cm, joint = FALSE)` leaves it out.
- More blocks are drawn exactly: a vector of coefficients (`X %*% beta`), the scale of an `asymmetric_laplace()`, a
  standard deviation or variance with a `half_t()` or `half_t_var()` prior, and a latent variable with an
  `asymmetric_laplace()` prior.
- `cond_plan()` has new arguments. `joint = list(c("beta", "gamma"))` draws blocks as one vector.
  `marginalize = list(theta = "zeta")` draws `theta` with `zeta` summed out. `cut = list(theta = "lt")` leaves the times
  out of the draw of the abilities, and the normal blocks that read the cut variable are drawn together after it. A
  warning says when they cannot be drawn together. `cond_ecm()` refuses a plan with a cut.
- An intercept and a slope are drawn together when the covariate is far from 0 (a year). They used to move very slowly.
  With `flat()` priors and a random intercept this can still happen; center the covariate then. The standard deviation
  of random effects with a `half_normal()` prior mixes better when the data say little about each effect.
- `init` takes a fit of `cond_ecm()`, `cond_cavi()` or `cond_gibbs()` of the same model and data. `cond_ecm()`, `cond_newton()`
  and `cond_cavi()` take one too.
- `cond_gibbs()` and `cond_setup()` have `thin`, `keep_mean` (means and standard deviations without storing the draws) and
  `progress`. They stop when fewer than 2 draws per chain would be kept. `cond_continue()` runs more sweeps of a fit.
- `cond_convergence()` gives rank-normalized R-hat and effective sample sizes; `summary()` of draws has `pars` and
  `diagnostics = "rank"`. The draws work with `coda::as.mcmc.list()` and `posterior::as_draws()`.
- `cond_gibbs()` stops, and returns no draws, when a density is `NaN` at the starting values, a draw is not finite, or
  an element never moved. It warns, and names the parameters, when the Metropolis steps are not tuned after the burn-in,
  when the draws still move in one direction, when they hardly move, or when the effective sample size of a Metropolis
  parameter is below 40 in a chain of 1000 draws or more. It also warns when the spike of a spike-and-slab prior is so
  narrow (a variance ratio above 1000) that the inclusion indicator rarely changes.
- `cond_sbc()`: simulation-based calibration of any fit that returns draws, also of `collapse = TRUE`.
  `cond_geweke(simulate_from = )` takes the prior and the data from another model.
  `cond_geweke()` runs 50 parts that start from the prior (`n_starts = `).
- `order_steps()` changes the order of the steps of a setup. `cond_callback_loglik()` and `cond_callback_person_fit()` follow the
  log-likelihood and the person fit during a fit. `keep_burn = TRUE` keeps the first sweeps, and `plot()` shows them.
- `cond_gibbs(collapse = TRUE)` warns when the draws hardly move. Models in which every person has their own grid, such as
  the models of responses and times, have a new Hamiltonian move, used when a gradient is cheap enough. Without `collapse`
  these models are still sampled faster. `collapse = TRUE` stops for `asymmetric_laplace()` data that read the integrated
  variable: its grid is too coarse.

## ECM and direct maximization

- `cond_newton()`: the same objective as `cond_ecm()`, maximized directly by Newton's method (Louis Hessian) or a
  quasi-Newton method. It returns the same kind of fit and is a check of an ECM fit that uses none of its steps.
- A variable that is normal given the other integrated variables (speed given ability) is integrated exactly, with 3
  nodes, which is several times faster. The print says which one; `analytic = FALSE` switches it off.
- `cond_ecm()` and `cond_se()` are faster when the predictor is linear in the integrated variables: normal responses,
  binary and binomial logit responses, and `ordered_logistic()`. Seconds, from 0.10.0 to 0.11.0:

  | 1000 persons, 20 items | `cond_ecm()` | `cond_se()` |
  |---|---|---|
  | responses and times, speed regressed on ability | 142 to 1.5 | 426 to 0.5 |
  | 2PL | 1.0 to 0.8 | 14 to 0.2 |
  | graded response, 4 categories | 2.0 to 1.3 | 101 to 0.5 |

  (Apple M4, 2 threads, on a computer that also did other work. The defaults of both versions.)
- `cond_ecm()` checks the grid after the fit. It warns when the nodes are more than 1.5 posterior standard deviations
  apart, when a finer grid moves the objective by more than 0.1, and when the standard deviation of the integrated
  variable falls between the nodes of a fixed grid. `cond_se()` gives `NA` when the distance is above 2.
  `cond_check_grid()` also takes a `cond_ecm()` or `cond_newton()` fit and says how far the estimates would move, in
  standard errors.
- A slope that goes to infinity can make the response function a step between two nodes. The log-likelihood is then wrong.
  `cond_ecm()` reports `converged = FALSE` and names the slope, and `logLik()` and `cond_fit_indices()` warn. `cond_se()`
  warns when a finer grid gives other standard errors.
- `cond_ecm()` stops less often at points that are not a maximum. The Newton steps use the absolute curvature with a
  limit on the step, and a gradient step when that fails. `converged = TRUE` also needs a check of the marginal
  objective: no direction that curves upward, and almost nothing to gain from a Newton step or, on a bound, from moving
  back into the range. When the check fails, the fit goes on from a better point; otherwise a warning names the elements.
  The check of the curvature is skipped for the bifactor reduction, and with `laplace()` when the gradient is almost 0.
  Data can still have several maxima, and `converged = TRUE` does not say that the highest one was found.
- Starting values come from the data and lie inside the range of the prior: intercepts, residual standard deviations,
  random effects (also written as `exp(lu) * z`), and Poisson, gamma, Weibull and negative binomial regressions. With
  outliers the middle half of the data gives the size. Loadings, standard deviations of random effects and the slopes of a
  nominal response model do not start at 0, because these are saddle points. With `cond_ecm(bounds = )`, starting values
  from the data or from the model are moved inside the bounds; those in `init` must lie inside.
- An adaptive grid that must move after every few steps does not use up `max_iter`: `cond_ecm()` takes Newton steps on the
  marginal objective between the placements. The fixed grid of a variable whose prior is estimated moves to the estimate.
- Models with `asymmetric_laplace()`: ECM could stop on the edge of a kink. It goes on with Newton steps on a rounded
  version of the density and compares the end points on the exact one. In 100 simulated quantile regressions the
  log-likelihood was within 0.001 of quantreg.
- `cond_ecm()` leaves `a = 0` in `a * (theta - b)` with `a >= 0`, where the likelihood does not depend on `b`. An item with a
  negative discrimination has no finite maximum with `a >= 0`: `a` goes to 0 and `b` to infinity.
- `cond_ecm()` warns when it reaches `max_iter`, when an estimate is on a declared limit or has no finite maximum (also when
  several coefficients go to infinity only together, as in a logistic regression with an empty cell), and when the standard
  deviation (scale) of a mixture class or of a latent variable goes to 0. The warnings have the classes
  `jaba_not_converged`, `jaba_boundary` and `jaba_coarse_grid`. A `dirichlet()` prior with alpha below 1 stops with
  the reason when a class becomes so small that the posterior has no mode.
- `cond_se()` and conditional ML say why a standard error is `NA`: an estimate that runs to infinity (complete separation,
  an item that everyone passes), or elements tied to such an estimate (`a` and `b` in `a * (theta - b)`).
- `cond_se()` gives `NA`, with one message that names them, for all parameters that the data do not identify (collinear
  covariates, for example), and standard errors for the others. All methods and all calls name the same parameters.
  Before, some gave huge numbers.
- Elements on your own `bounds` no longer give a warning about an infinite estimate. Elements held by `fix()` keep their
  values, also outside the `bounds`.
- A step of your own that writes `ctx$weights` stops with a message: the weights are read-only. The change was ignored.
- A 0/1 response stored as a factor stops with a message that says how to turn it into numbers.
- `cond_check_ecm()` also reports the one-sided derivative on a bound, the distance between the nodes, the change on a
  finer grid, the rows that are not used once, the effect of merging persons, and standard deviations that go to 0.
- `summary()` of a fit has `z`, `p`, `pars` and `method`.

## Variational inference and pieces for your own steps

- `cond_cavi()`: variational inference with normal, lognormal, logit, probit and binomial rows, categorical rows with a
  `dirichlet()` vector, and probabilities with a `beta()` prior. Variables marked `quadrature()` or `enumerate()` are
  integrated out on moving nodes or over their classes, together when a person has both; `collapse = FALSE` gives each
  its own distribution. The lower bound of the log evidence rises in every sweep, and a fall is reported.
- `cond_cavi()` runs several starting values in models with classes, and in models with loadings times person parameters
  that are not integrated out, and keeps the best solution. The starts follow the data, so the unit of the data does not matter.
  `cond_check_cavi(fit, n_start = 50)` looks for a better solution from other starts.
- `cond_ecm()` and `cond_cavi()`: a slope that depends on a covariate, `(a + d * x) * theta`, starts at the values of the
  model. Before, `d` was moved away from 0, and `cond_ecm()` could stop at a worse maximum.
- The standard deviations of variational inference are too small, and every table says so. `vcov()`, `summary()` and
  `confint()` of a `cond_cavi()` fit have `method = "lr"`: linear response standard deviations for all parameters
  (Giordano, Broderick and Jordan, 2018). They are much closer to the posterior.
- `cond_cavi()` works for a model with classes and only one unit. It stops when the values held by `fix()` give an
  observation probability 0, also when all elements of the probability are held. `predict()` of a fit and a negative or
  unknown power of a parameter (`a^-2`) stop with a message that says what to use.
- `cond_check_cavi()` checks that the bound cannot be raised near the solution, and runs other starts.
- Pieces for your own steps: `add_move()`, `cond_step_mala()`, `cond_gradient()`, `cond_draw_normal()`, `cond_draw_mvn()`,
  `cond_draw_invgamma()`, `cond_draw_invwishart()`, `cond_draw_probit()`,
  `cond_draw_ald()`, `cond_draw_mean_mvn()`, `cond_draw_cor()` and `cond_draw_items()` for sampling, `cond_nodes()`,
  `cond_node_weights()`, `cond_expected_pg()`, `cond_artificial_data()` and `cond_item_step()` for EM. `ctx$memory` keeps
  values from sweep to sweep.

## Models and data

- `cond_support()` lists what the engines can compute. `cond_model()` checks a model against the same table and stops,
  with the names of your variables and what to write instead, before anything is computed.
- New distributions: `weibull()`, `negative_binomial()`, `zero_inflated_poisson()`, `shash()`, `pc_sd()`, `pc_prec()`,
  `half_t(df, scale)` for a standard deviation and `half_t_var(df, scale)` for a variance whose square root is half-t.
  `half_t_var()` is infinite at 0: with few persons and a small variance the posterior mode can lie there, and a warning
  says which prior avoids it.
- `|> censor()` works for observed `normal()`, `lognormal()`, `student_t()`, `logistic()`, `exponential()`, `gamma()`,
  `inv_gamma()`, `weibull()` and `beta()` data. A censored row adds the log probability of its tail.
- `p ~ dirichlet(a, dim = J)` with one probability vector for each item, class or group: `p[item, ]`,
  `p[item, z[person], ]`, `w[g, ]`. `categorical(logit = lg[item, z[person], ])` works in `cond_ecm()`.
- Rows with a missing response are left out, with a message that gives the count. A missing index or covariate stops.
  `cond_gibbs()` draws the missing values of a covariate that has a distribution.
- `cond_model()` stops for an index of 0 or one larger than its variable, a response above the number of categories, and
  a response without variation whose standard deviation can go to 0. Elements that no row reads are named in a message.
- `cond_model()` warns when the elements of an `ordered()` variable have different priors with unknown parameters: the
  density is not divided by the probability of the order. `cond_simulate()` and `cond_geweke()` refuse such a model.
- `coef()`, `summary()`, `vcov()`, the draws and the messages use the labels of the data. When an index is a factor or a
  character vector, or when `cond_model(coords = )` gives labels, an element is `b[item01]` and not `b[1]`.
- `cond_model()` keeps the model, the data and the starting values it was given (`cm$source`), and the results of
  `cond_gibbs()` keep the model (`fit$cm`).

## Simulation, tables and help

- `cond_simulate()` also takes a model that is not compiled, a design from `rt_design()` and true values (`at = `). The
  result keeps the true values, and `cond_recovery()` compares a fit with them. `cond_simstudy()` repeats this.
  `cond_simulate(fit)` returns data of new persons at the estimates of a `cond_ecm()` fit.
- `cond_fit_set()` fits one model for several values of a constant, such as quantile levels, with `coef()`, `summary()` and
  `plot()` for the set. Models with `asymmetric_laplace()` are fitted with `cond_gibbs()`, the others with `cond_ecm()`.
- `cond_equations()` writes any model as equations, in Unicode or in LaTeX, before or after a fit.
- All results print in one table style. `as.data.frame(summary(fit), wide = TRUE)` has one row per item, and tables print
  as tables in knitr documents. `plot()` of a fit shows the estimates with intervals, or the trace.

# jaba 0.10.0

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
  converged with no message. `print()` says so too. When only some of the classes coincide (two of three, say) it
  names them. Classes that the model cannot tell apart by design are not reported.
- A Gibbs sweep is faster with the same draws, bit for bit. One thread, time per sweep: 2PL with 200 persons and 10
  items 1.75 times faster, 2000 persons and 20 items 1.18 times, a normal hierarchy 1.62 times, a 2-class LCA 1.66
  times. The group moves evaluate the arguments of the priors once per move, and rewritten expressions are kept.
- Printing a `cond_model()` object shows its variables and graph; it used to print the whole list with the data.
- `?cond_model`, `?cond_ecm` and `?cond_gibbs` have examples.
- The help pages are now rendered from markdown (`code` and links were shown as typed before).
- `cond_mermaid()`, `cond_dot()` and `plot()` draw a model as Mermaid text, Graphviz DOT text or a base R plot.

# jaba 0.3.0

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

- **自訂分配**：`cond_distribution("gumbel", c("mu", "beta"), logd = function(x, mu, beta) ...)` 登記之後，模型裡可以寫 `y ~ gumbel(m[g], s, observed = TRUE)` 或 `b ~ gumbel(0, 1, dim = J)`。只收每列一個數、引數都是純量的分配。套件不知道它的形式，所以相關的參數在 Gibbs 用 MH，在 ECM 用數值牛頓法。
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
- **貝氏 lasso**：`b ~ double_exponential(0, s)`（要 jaba.graph 0.4.2）。ECM 是軟門檻，Gibbs 是 Park 與 Casella 的尺度混合。
- **尖峰與厚板**：`gam ~ bernoulli(pi)` 與 `lam ~ normal(0, sqrt(gam * v1 + (1 - gam) * v0))` 是 SSVS。`gam` 加 `|> enumerate()` 是 EMVS，要從好的起始值（例如 ML）開始，不然會停在全部是尖峰的局部極大。
- **bifactor**：一般因素 `g ~ normal(0, 1, dim = N) |> quadrature()` 加特定因素 `s ~ normal(0, 1, dim = c(N, S)) |> quadrature()` 自動做維度縮減，每人的成本是 S Q^2。
- **Stroud 7**：`cond_ecm(n_nodes = "stroud7")` 給 3 到 6 維的 multi_normal，3 維 27 點。不做適應時偏粗，不是預設。
- **多維 GRM**：multi_normal 的非共軛子宣告（次序反應）在 Gibbs 改用逐單位 MH。
- **探索式 CDM**：二元、加法主效果的 SSVS 版（見 `tests/testthat/test-ecdm.R`）。
- **廣義 EM**：沒有封閉解的 CM 步（次序與名義題目的參數）預設只走一步牛頓（`cond_ecm(cm_steps = 1)`）。PCM、GPCM、GRM、TPPCM 快 7 到 13 倍，收斂到同一個解。
- **觀測資料檢查**：`cond_model()` 擋下超出定義域的觀測值（bernoulli 的 2、poisson 的負數或小數、NA）。截斷常數在兩尾不再下溢。
- **記憶體保護**：ECM 建格點前估計主要陣列大小，超過實體記憶體一半就報錯。`options(jaba.memory_limit_gb = )` 可改，`Inf` 關掉。
- **Gibbs 的 MH 提議**：`cond_gibbs(mh = "newton")`（預設）把共用單位的區塊（一題的 `a` 與 `cc`）合成一組，用燒入期學到的曲率一次提議整組。每 5 次掃描有一次改用隨機漫步。`mh = "rw"` 回到逐元素隨機漫步。
- **群移動**：`cond_gibbs(moves = TRUE)`（預設）自動找出讓概似不變的平移、縮放與剪切（`theta + d` 配切點 `+ a d`，`theta * k` 配 `a / k`，`zeta + d theta` 配 `rho - d`），沿著軌道用切片抽樣。`cond_check_mixing()` 用完整的對數聯合密度檢查這兩種步驟。GRM、PCM、GPCM、NRM、TPPCM 的 ESS／秒明顯提高。共軛的 2PL 只提高一點（每秒 55 → 64）。
- **式子的 C++ 求值**（`R/expr.R`、`src/expr.cpp`）：宣告的式子第一次用到時編譯，索引只算一次，之後求值、算概似、加總在一個多緒的 C++ 迴圈做完。每個式子先抽幾列和逐列求值比對，不一致就改走逐列求值。經過類別變數的索引與不認得的函數照舊走 R。Gibbs（N = 1000，J = 8，3000 次掃描，4 執行緒）：GRM 37.8 → 10.0 秒，TPPCM 48.7 → 13.0，NRM 222.8 → 10.4，2PL（J = 10）12.2 → 4.9。
- **亂數**：`cond_gibbs(rng = "stream")` 成為預設，PG 與 probit 擴充變數多緒抽，結果和執行緒數無關。`rng = "r"` 用 R 的亂數，單緒。
- **修正**：`X %*% b` 與 `inprod()` 以前把所有列加總成一個數，平均是錯的。
- **聯合 CM 步**：同一題的斜率與截距走一步聯合牛頓。NRM 的 ML 從 5.9 秒降到 1.1 秒（N = 1000，J = 8），和 TPPCM 同速。
- **非對稱 Laplace**：`asymmetric_laplace()` 的概似在 Gibbs 用常態混合（Kozumi 與 Kobayashi，2011），平均的區塊是共軛的。ECM 會警告：密度有折點，積分不準。
- **測過的 RT 與其他模型**（`tests/testthat/test-rt.R`）：聯合 RT-IRT（null、latreg、cross）、testlet、條件相依、右設限、MNLFA、rank-1 TPPCM、LNIRT。右設限寫成 `one ~ bernoulli(probit = (mu - lim) / s)`，rank-1 寫成 `disc = al[item] * g[1:L]`。
- **多變量常態抽樣**：`mvn_draw` 改用 libjaba 的 `rmvn_prec`，一次呼叫抽所有單位，抽樣和舊版相同，CFA 的 Gibbs 快 4.6 倍。
