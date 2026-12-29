# jaba

English | [繁體中文](README.zh-TW.md)

jaba reads a model written with `jaba_model()`, decides how each block of parameters is updated, and runs a Gibbs sampler or an ECM algorithm from that one plan. You write the model. You do not derive the full conditional distributions by hand.

Version: 0.12.0. See [NEWS.md](NEWS.md) for the changes in each version.

Status: under development. The interface may still change, the package is not on CRAN, and there is no paper describing it yet. Results checked against other software are under [Verified results](#verified-results), and the limits under [Known limitations](#known-limitations).

## Terms

jaba has its own words for a few textbook things. This README uses them as follows.

| Word here | Textbook term |
|---|---|
| declaration | One statement of the model: a prior (`b ~ normal(0, 1.5, dim = J)`) or a likelihood (`y ~ bernoulli(...)`) |
| block | The parameters of one declared variable, updated together (all item slopes `a`, for example): a block of a blocked Gibbs sampler |
| child declaration | A statement that reads the block, so a factor of its full conditional distribution |
| plan, update | The form of the full conditional chosen for each block: a conjugate draw (normal, gamma, ...) or Metropolis–Hastings (MH) |
| augmentation variable | The auxiliary variable of data augmentation: Pólya–Gamma for a logit link, the latent normal response of Albert and Chib for a probit link |
| sweep | One Gibbs iteration over all blocks |
| `quadrature()` variable, integrated variable | A continuous latent variable or random effect that is integrated out numerically: theta in IRT, the factors in CFA, the random effects of a mixed model |
| `enumerate()` variable | A discrete latent variable that is summed out: the class of a latent class or mixture model |
| node | Quadrature point |
| unit | The level that carries the latent variable: a person, a subject, a cluster |
| `prior = "ml"` | Marginal maximum likelihood (MML), the estimator of mirt, lavaan and lme4 |
| `prior = "map"` | Posterior mode (Bayes modal estimation): the priors of the parameters stay in the objective |
| ECM, CM step | Expectation conditional maximization: EM whose M step is one conditional maximization per block |
| `eap`, `psd` | Posterior mean (EAP score) and posterior SD of a person's latent value |
| `collapse` | In `cond_ecm()`: persons with the same response pattern are computed once. In `cond_gibbs()`: a collapsed sampler, which draws the parameters with the latent variable integrated out |
| step, callback, `ctx` | The words of the luz package: a named part of one iteration, a function called at a fixed point of the loop, and the object that holds the current state |
| outer layer (table of related packages) | The parameters left after the latent variables are integrated out: item parameters, fixed effects, variance components |
| functional model (table of related packages) | A model given as a list of R functions (the parameters and the log joint density) |

## Installation

You need R 4.4 or later and a C++ compiler (Rtools on Windows).

```r
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba.graph")
remotes::install_github("jiewenTsai/jaba.rcpp")
```

`jaba` is self-contained: its minimal C++ sampler and distribution kernels are vendored directly under `src/libjaba/` (zero external `libjaba` dependency).

## The `jaba` Big 5 Ecosystem

| Package | Language | Role |
|---|---|---|
| **[jaba.graph](https://github.com/jiewenTsai/jaba.graph)** | R | Shared model DSL, `jaba_graph()`, 5-slot GLLVAM view/spec exporter, and post-processing generics. |
| **[pyjaba](https://github.com/jiewenTsai/pyjaba)** | Python | Standalone float64 PyTorch + SciPy 3-layer GLLVAM & MADL inference engine (`cvb`, `iwvi`), `jaba.graph`-compatible DSL, native `torch.nn.Module` API, and 5 extension registries. |
| **[jaba.torch](https://github.com/jiewenTsai/jaba.torch)** | R | Thin R bridge (`cmdstanr`-style) running a fork-safe persistent Python worker synced from `pyjaba` (`cvb()`, `iwvi()`). |
| **[jaba.nuts](https://github.com/jiewenTsai/jaba.nuts)** | R | Lightweight direct `jaba_graph()` → `RTMB` → `tmbstan` HMC/NUTS backend (`laplace = FALSE/TRUE`) covering both GLLVAM and general models. |
| **[jaba](https://github.com/jiewenTsai/jaba.rcpp)** | R / Rcpp | **This package.** Self-contained C++ `gibbs()` (universal MCMC fallback) and `ecm()` (MAP/ML/CML) engine planned from the graph, plus psychometric scoring, SE, and diagnostic tools. |
| **[jw.tutor](https://github.com/jiewenTsai/jw.tutor)** | R | Tutorials for `jaba` in English and in Chinese. |

## Quick start

All code in this README runs from top to bottom in one session. The data are a simulated 2PL (200 persons, 8 items) in long format, one row per response.

```r
library(jaba.graph)
library(jaba.rcpp)

set.seed(1)
N <- 200
J <- 8
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)
theta <- rnorm(N)
a <- runif(J, 0.7, 1.5)
b <- rnorm(J)
y <- rbinom(N * J, 1, plogis(a[item] * (theta[person] - b[item])))
data <- list(y = y, person = person, item = item, N = N, J = J)

model <- jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
})

cm <- cond_model(model, data)
plan <- cond_plan(cm)
plan
#> jaba plan: one block per variable
#> block    n  support      children   update
#> a        8  (0, Inf)     y (logit)  normal
#> b        8  (-Inf, Inf)  y (logit)  normal
#> theta  200  (-Inf, Inf)  y (logit)  normal
#> together: a + b (one proposal per item, before their own draws)

fit_ecm <- cond_ecm(cm, plan)                   # posterior mode, with the ability integrated out
fit_ecm
#> jaba ECM (map): 16 iterations, converged = TRUE, objective = -904.468572
#> Nodes: theta 15; placed for every person, 2 times
#> SQUAREM: 30 ECM steps, 14 of 14 extrapolations accepted
#> E-step on 80 response patterns of 200 persons
print(summary(fit_ecm), digits = 3)             # estimates, standard errors, intervals
#> Posterior mode, 95% intervals
#> par   estimate     se       z       p   lower   upper
#> a[1]     1.340  0.313                   0.847   2.119
#> a[2]     0.780  0.196                   0.477   1.276
#> a[3]     1.422  0.277                   0.971   2.085
#> a[4]     1.597  0.297                   1.109   2.300
#> a[5]     1.010  0.231                   0.645   1.580
#> a[6]     0.998  0.232                   0.633   1.573
#> a[7]     0.872  0.218                   0.535   1.423
#> a[8]     1.259  0.258                   0.843   1.880
#> b[1]    -1.989  0.337  -5.899  <0.001  -2.650  -1.328
#> b[2]     2.735  0.590   4.634  <0.001   1.578   3.891
#> b[3]     0.568  0.154   3.687  <0.001   0.266   0.871
#> b[4]     0.304  0.133   2.278   0.023   0.042   0.565
#> b[5]     0.183  0.172   1.063   0.288  -0.154   0.520
#> b[6]     0.479  0.190   2.525   0.012   0.107   0.850
#> b[7]    -0.140  0.189  -0.742   0.458  -0.511   0.230
#> b[8]     0.543  0.165   3.286   0.001   0.219   0.866
#> The standard errors, z and p include the priors.
logLik(fit_ecm)
#> 'log Lik.' -887.9257 (df=16)
AIC(fit_ecm)
#> [1] 1807.851

fit_gibbs <- cond_gibbs(cm, plan, n_iter = 2000, n_burn = 1000)
print(head(summary(fit_gibbs), 4), digits = 3)  # posterior mean, SD, quantiles, ess, rhat
#> par    mean     sd   q2.5    q50  q97.5      ess   rhat
#> a[1]  1.347  0.315  0.814  1.318  2.016  545.933  1.001
#> a[2]  0.784  0.185  0.460  0.768  1.175  815.490  1.002
#> a[3]  1.408  0.277  0.885  1.400  1.993  579.643  1.001
#> a[4]  1.577  0.303  1.031  1.561  2.225  622.075  1.002
```

A `cond_ecm()` fit has `coef()`, `vcov()`, `confint()`, `logLik()`, `nobs()`, `AIC()`, `BIC()`, `anova()`, `summary()` and `plot()`. `prior = "map"` (the default) finds a posterior mode. `logLik()` then gives the log-likelihood at the mode, without the priors, and `AIC()` and `BIC()` use it. `prior = "ml"` maximizes the likelihood itself. In these data the second item hardly depends on the ability, and maximum likelihood gives it an extreme difficulty:

```r
fit_ml <- cond_ecm(cm, plan, prior = "ml")
c(map = coef(fit_ecm)[["b[2]"]], ml = coef(fit_ml)[["b[2]"]])
#>      map       ml
#> 2.734537 5.509149
c(map = AIC(fit_ecm), ml = AIC(fit_ml))
#>      map       ml
#> 1807.851 1804.431
```

`cond_gibbs(cm, init = fit_ecm)` starts the chains at a fit. Variational inference is in the package jaba.torch.

### More than one chain

`cond_gibbs()` runs one chain by default. The `rhat` of `summary()` then compares the first half of that chain with the second half. It shows a chain that is still drifting. It cannot show a chain that is stuck in one of several modes. To check for that, run several chains. They start at different random points, or at the values you give in `init`.

```r
fit_4 <- cond_gibbs(cm, plan, n_iter = 2000, n_burn = 1000, chains = 4)
max(summary(fit_4)$rhat)
#> [1] 1.002078
cond_convergence(fit_4)                         # rank-normalized R-hat and effective sample sizes
#> Convergence: 4 chains, 8000 draws; effective draws >= 400, R-hat <= 1.01
#> check    n  ess_ok  rhat_ok   min_ess  max_rhat  passed
#> a        8   1.000    1.000  2097.422     1.002  TRUE
#> b        8   1.000    1.000  3635.122     1.001  TRUE
#> theta  200   1.000    1.000  4293.438     1.002  TRUE
#> Worst elements:
#> par        ess_bulk  ess_tail   rhat
#> a[2]       3158.546  3599.196  1.002
#> theta[75]  4359.068  6573.321  1.002
#> a[4]       2097.422  4194.728  1.001
#> a[8]       2145.112  3993.528  1.002
#> a[6]       2511.614  3993.835  1.002
#> All checks passed
```

With several chains, each chain is split in two and `rhat` compares all the halves. The example below is a latent class model with 2 classes (200 persons, 6 items). The two chains start from values with the class labels swapped.

```r
set.seed(1)
N <- 200
J <- 6
K <- 2
p_true <- matrix(runif(J * K), J, K)
p_true[, 1] <- seq(0.15, 0.35, length.out = J)
p_true[, 2] <- seq(0.85, 0.65, length.out = J)
cls_true <- sample(K, N, replace = TRUE, prob = c(0.6, 0.4))
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)
lca_data <- list(y = rbinom(N * J, 1, p_true[cbind(item, cls_true[person])]),
  person = person, item = item, N = N, J = J, K = K)

lca <- jaba_model({
  w ~ dirichlet(rep(1, K))
  p ~ beta(1, 1, dim = c(J, K))
  cls ~ categorical(w, dim = N) |> enumerate()
  y ~ bernoulli(p = p[item, cls[person]]) |> manifest()
})
cm_lca <- cond_model(lca, lca_data)

init_1 <- cm_lca$values
init_1$p <- matrix(rep(c(0.2, 0.8), each = J), J, K)
init_2 <- cm_lca$values
init_2$p <- matrix(rep(c(0.8, 0.2), each = J), J, K)

set.seed(1)
one <- cond_gibbs(cm_lca, n_iter = 1000, n_burn = 500, init = init_1, monitor = c("w", "p"))
max(summary(one)$rhat)
#> [1] 1.002416
two <- cond_gibbs(cm_lca, n_iter = 1000, n_burn = 500, init = list(init_1, init_2),
  monitor = c("w", "p"), chains = 2)
max(summary(two)$rhat)
#> [1] 8.974446
```

One chain looks fine. The two chains together show that they sit in different modes. `rhat` and `ess` of `summary()` are not rank-normalized (they equal `posterior::rhat_basic()`); `cond_convergence()` and `summary(draws, diagnostics = "rank")` are. The chains run one after another, not in parallel. `cond_continue(draws)` adds more sweeps to a fit.

## Functions

| Task | Function | What it does |
|---|---|---|
| Data | `cond_data()`, `rt_design()` | Turns a data frame (one row per person, or per person and item) into the data of a model and checks the coding |
| Ready-made models | `rt_model()`, `rt_priors()` | Models for responses and response times, written as ordinary model code |
| Build the model | `cond_model()`, `cond_support()` | Reads the jaba.graph model and the data, checks the observed values and builds the declaration-level graph. `cond_support()` lists what the engines can compute |
| Plan | `cond_plan()` | One row per block: its support, the declarations that read it, and its update (normal, gamma, discrete, multivariate normal, MH and others). `joint`, `marginalize` and `cut` change how blocks are drawn together |
| Gibbs sampling | `cond_gibbs()`, `cond_continue()`, `cond_convergence()` | Pólya–Gamma augmentation for logit, Albert–Chib for probit, exact draws for conjugate blocks, MH for the rest. `collapse = TRUE` integrates the ability out before sampling |
| ECM | `cond_ecm()` | The posterior mode or marginal maximum likelihood by Gauss–Hermite quadrature, with SQUAREM acceleration and an exit from saddle points |
| Direct maximization | `cond_newton()` | The same objective, maximized by Newton's method. A check of an ECM fit that uses none of its steps |
| Several values of a constant | `cond_fit_set()` | One fit for each value, for example each quantile level |
| Standard errors | `cond_se()` | Louis' information, a numerical Hessian, the cross-product or the sandwich, and the delta method |
| Persons | `cond_scores()`, `cond_reliability()`, `cond_person_fit()`, `cond_preknowledge()` | Person scores with standard errors, reliability, person fit of the response times, tests for items known before the test |
| Compare models | `cond_fit_indices()`, `cond_marginal_loglik()`, `anova()` | DIC, WAIC and LOO from the likelihood with the persons integrated out; `AIC` and `BIC` after ECM, also with priors |
| Tests and derived quantities | `anova()`, `cond_score_test()`, `cond_lm_test()`, `cond_derived()` | Likelihood ratio tests, parameter invariance along a variable of the persons, a term that the model does not have, and functions of the parameters |
| Conditional maximum likelihood | `cond_model(..., cml = "theta")` | CML and Bayesian CML for the Rasch family |
| Simulation | `cond_simulate()`, `cond_recovery()`, `cond_simstudy()` | Data from a model with true values, a comparison of a fit with them, and repetitions of both |
| Show and change the steps | `cond_setup()`, `cond_steps()`, `set_step()`, `add_step()`, `order_steps()`, `add_move()`, `cond_fit()`, `cond_callback()` | In the manner of luz: the algorithm is a list of named steps. You can replace one step or attach callbacks |
| Pieces for steps | `cond_draw_*()`, `cond_step_mala()`, `cond_gradient()`, `cond_log_conditional()`, `cond_nodes()`, `cond_node_weights()`, `cond_expected_pg()`, `cond_artificial_data()`, `cond_item_step()` | Random draws, gradients and the E and M steps of item response models |
| Checks | `cond_check_conditionals()`, `cond_geweke()`, `cond_sbc()`, `cond_check_ecm()`, `cond_check_mixing()`, `cond_check_grid()` | Generic checks that run on any model that can be planned |
| Equations and graphs | `cond_equations()`, `cond_mermaid()`, `cond_dot()`, `plot()` | The model as equations (Unicode or LaTeX), and its DAG, moral graph or plan as Mermaid text, Graphviz DOT text or a base R plot |
| Your own distribution | `cond_distribution()` | Registers a log density of your own |

Two things are in the separate package jaba.code: `cond_code()`, which writes the sampler or the ECM as plain R code that you can read and change, and the message graph and rules (`cond_messages()`, `cond_rules()`).

Supported models: IRT (2PL, probit, PCM, GPCM, GRM, NRM, TPPCM), multiple groups, bifactor, latent class and mixture models, cognitive diagnosis models, CFA, growth curves and SEM, response time models, smooth curves, the Bayesian lasso and spike-and-slab priors. The sections below describe most of them. Multiple groups, bifactor, the lasso and spike-and-slab priors have no section here; their models are in `tests/testthat/` (`test-start.R`, `test-bifactor.R`, `test-lasso.R`, `test-spikeslab.R`).

## Responses and response times

`rt_model()` writes five models: responses only (`"irt"`), responses and lognormal times (`"null"`), with covariates for ability and speed (`"latreg"`), with speed regressed on ability (`"latent"`), and with an effect of ability on every log time (`"cross"`). `quantile =` replaces the lognormal times by a quantile model. The result is model code that you can print and change.

```r
set.seed(1)
rt_data <- cond_simulate(rt_model("null"), rt_design(300, 6), at = list(a = 1.2, b = c(-1, -0.5, 0, 0, 0.5, 1),
  lambda = 3.5, sigma2 = 0.25, cc = 0.3, v = 0.2))
fit_rt <- cond_ecm(cond_model(rt_model("null"), rt_data))
print(head(as.data.frame(summary(fit_rt), wide = TRUE), 3), digits = 2)
#>    index    a a_se     b b_se lambda lambda_se sigma2 sigma2_se
#> 1 item01 1.15 0.25 -1.21 0.23    3.5     0.044   0.27     0.026
#> 2 item02 0.81 0.20 -0.77 0.22    3.5     0.044   0.29     0.027
#> 3 item03 1.26 0.26  0.22 0.12    3.5     0.043   0.24     0.023
cond_derived(fit_rt)
#> Derived quantities (delta method, 95% intervals)
#> par                estimate     se  lower  upper
#> var_speed             0.304  0.028  0.253  0.365
#> cor_ability_speed     0.547  0.067  0.403  0.665
```

Tutorials, in English and in Chinese, are in the package [jw.tutor](https://github.com/jiewenTsai/jw.tutor). `inst/examples/` has scripts for a testlet model, ability and times with several dimensions, a speed that changes during the test, conditional dependence, person fit and item preknowledge.

## How the planner decides

Each estimated variable is one block. A block gets an exact normal draw (`normal`) when all three conditions hold.

1. Its prior is normal. It may be truncated.
2. Every declaration that reads it has a logit, probit or normal likelihood.
3. It enters the linear predictor linearly and does not enter a scale parameter.

Condition 3 is checked numerically. The planner sets the block to 0, to 1 and to random values, and evaluates the linear predictor each time under two random states of the other variables. The block passes only if the predictor equals `c0 + c1 * x` every time (error below 1e-8). So `a`, `b` and `theta` of the 2PL are all normal blocks, and `s` in `theta / s` is not.

A precision block gets an exact gamma draw (`gamma`). The conditions: the prior is an untruncated `gamma(alpha, beta)`, every declaration that reads the block is a normal (or lognormal) likelihood whose mean does not contain the block, and the precision `1 / sd^2` equals `c * x` with `c` free of the block. Examples are `y ~ normal(mu, 1 / sqrt(tau))` and the hierarchical `beta ~ normal(0, 1 / sqrt(phi))`. This too is checked numerically. The conditional is Gamma(alpha + n / 2, beta + Σ c r² / 2), where r is the response minus the mean.

A variance block gets an exact inverse gamma draw (`invgamma`). The conditions are the same, with the prior `inv_gamma(alpha, beta)` (Stan's parameterization: beta is a scale) and `sd^2 = c * x`, as in `y ~ normal(mu, sqrt(s2))`. The conditional is InvGamma(alpha + n / 2, beta + Σ r² / (2 c)). A standard deviation or variance with a `half_t()` or `half_t_var()` prior is drawn exactly too, through a mixture of inverse gamma distributions. A standard deviation with another prior (`sigma ~ half_normal(1)` with `normal(mu, sigma)`) gets MH.

Three more things are drawn together or exactly. The coefficients in `X %*% beta` are one vector. The rows of `asymmetric_laplace()` data become normal rows given one more latent variable. The slope and the difficulty of an item are also proposed together, because they are strongly correlated.

Every other block gets Metropolis–Hastings (`mh`). The proposals are made on the log or logit scale of the prior's support, with the Jacobian. `cond_gibbs(mh = "rw")` is a random walk with one proposal per element. During burn-in the step size is tuned every 50 sweeps towards an acceptance rate of 0.44. The default, `mh = "newton"`, proposes the elements of a unit together (an item's slope and cutpoints, for example) from a normal approximation whose curvature is learned during burn-in, and uses the random walk in every fifth sweep. With fewer than 200 burn-in sweeps it is the random walk throughout.

The three kinds of child declaration give one formula. For each element of a block, the precision and the linear term are sums over the rows of its child declarations:

| Child declaration | Augmentation variable | Added to the precision | Added to the linear term |
|---|---|---|---|
| logit (Pólya–Gamma) | ω ~ PG(n, η) | ω c1² | c1 (y − n/2 − ω c0) |
| probit (Albert–Chib) | z ~ N(η, 1), truncated | c1² | c1 (z − c0) |
| normal or lognormal | none | c1² / s² | c1 (y − c0) / s² |

Here η = c0 + c1 x, and x is the element of the block that the row reads.

## Models

### Latent class models, mixtures and binary attributes

A categorical variable (with a `categorical(w)` or `bernoulli(p)` prior) is planned as `discrete`. It is drawn by enumeration: each element is set to each of its possible values, the prior plus the log-likelihood of all child declarations is computed, and a value is drawn in proportion. This is the exact conditional, whatever the distributions of the child declarations.

A categorical variable often sits in the index of another parameter, as in `p[item, cls[person]]` or `mu[z]`. Which element of `p` a row reads then depends on the current class. The planner marks such a child declaration as dynamic and recomputes the mapping from the current classes before every update. So `mu` is still a normal block and `s2` is still an inverse gamma block.

Two more conjugate blocks:

- `dirichlet`: `w ~ dirichlet(alpha)`, and every declaration that reads `w` is `categorical(w)`. The conditional is Dirichlet(alpha + the number of units in each class). With `p ~ dirichlet(alpha, dim = J)` every row is its own probability vector, read as `categorical(p[item, ])` or `categorical(p[item, z[person], ])`.
- `beta`: `p ~ beta(a, b)` without truncation, and every declaration that reads it is `bernoulli(p = p[...])` or `binomial` with the element itself as the probability (checked numerically). The conditional is Beta(a + successes, b + failures). A probability that is not the element itself, such as `0.2 + 0.6 * g`, gets MH.

Tested models (the latent class model is `lca` above):

```r
# normal mixture
gmm <- jaba_model({
  w ~ dirichlet(rep(2, K))
  mu ~ normal(0, 5, dim = K)
  s2 ~ inv_gamma(3, 2)
  z ~ categorical(w, dim = N) |> enumerate()
  x ~ normal(mu[z], sqrt(s2), observed = TRUE)
})

# binary attributes (the skeleton of DINA, with guessing and slipping fixed)
skeleton <- jaba_model({
  pa ~ beta(2, 2, dim = J)
  al ~ bernoulli(pa, dim = c(N, J)) |> enumerate()
  y ~ bernoulli(p = 0.2 + 0.6 * al[person, item], observed = TRUE)
})
```

### CFA and multidimensional theta

A `multi_normal()` variable is planned as `mvnormal`. Each row (each person) is a D-dimensional vector. The declarations that read it may be logit, probit or normal. Each row of such a declaration may read elements of one person only, and the linear predictor must be affine in that person's vector: η = c0 + c′x_i. c may have several nonzero elements, so cross-loadings and multidimensional IRT (a1 θ1 + a2 θ2) are covered. c0 and c are found numerically (the vector is set to 0, then to 1 in one dimension at a time) and then checked at random values. Each person's conditional is multivariate normal with Q_i = P0 + Σ h c c′ and b_i = P0 m + Σ c t, where h and t are the terms of the table for normal blocks.

There are two conjugate blocks for covariance matrices:

- `invwishart`: `Phi ~ inv_wishart(nu, Sigma)`, and every declaration that reads it is `multi_normal(..., cov = Phi)` with a mean free of Phi. The conditional is IW(nu + n, Sigma + Σ (x − m)(x − m)′).
- `wishart`: `P ~ wishart(nu, Sigma)` with `multi_normal(..., prec = P)`. The conditional is W(nu + n, (Sigma⁻¹ + Σ (x − m)(x − m)′)⁻¹).

A tested CFA:

```r
cfa <- jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N)
  y ~ normal(nu[item] + lam[item] * eta[person, fac[item]], sqrt(psi[item]), observed = TRUE)
})
```

The plan: `lam` and `nu` are normal, `psi` is invgamma, `Phi` is invwishart and `eta` is mvnormal.

For maximum likelihood, mark the factors with `|> quadrature()`. The block below fixes the loading of one marker item per factor at 1 (`mk`), as lavaan does, and compares the fit with `lavaan::cfa()`. The data are simulated: 300 persons, 6 items, two factors with correlation 0.5.

```r
set.seed(1)
N <- 300
J <- 6
fac <- rep(1:2, each = 3)                       # items 1 to 3 load on factor 1, items 4 to 6 on factor 2
eta_true <- matrix(rnorm(N * 2), N) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
lam_true <- rep(c(1, 0.8, 1.2), length.out = J)
nu_true <- seq(-0.5, 0.5, length.out = J)
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)
y <- rnorm(N * J, nu_true[item] + lam_true[item] * eta_true[cbind(person, fac[item])], sqrt(0.4))
cfa_data <- list(y = y, person = person, item = item, fac = fac, N = N, J = J,
  zero = c(0, 0), I2 = diag(2), mk = c(1, 0, 0, 1, 0, 0))

cfa_ml <- jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N) |> quadrature()
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) * eta[person, fac[item]],
    sqrt(psi[item]), observed = TRUE)
})
fit_cfa <- cond_ecm(cond_model(cfa_ml, cfa_data), prior = "ml", tol = 1e-9, n_nodes = 5)
sprintf("%.3f", tail(fit_cfa$objective, 1))     # the marginal log-likelihood
#> [1] "-2398.621"

Y <- as.data.frame(matrix(y, N, J, dimnames = list(NULL, paste0("y", 1:6))))
fit_lavaan <- lavaan::cfa("f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6", data = Y, meanstructure = TRUE)
sprintf("%.3f", lavaan::logLik(fit_lavaan))
#> [1] "-2398.621"
round(matrix(fit_cfa$values$Phi, 2), 3)         # factor covariance matrix
#>       [,1]  [,2]
#> [1,] 0.972 0.493
#> [2,] 0.493 1.265
round(lavaan::lavInspect(fit_lavaan, "cov.lv"), 3)
#>       f1    f2
#> f1 0.972
#> f2 0.493 1.265
```

### Growth curves and SEM

The person intercepts and slopes of a growth curve are written as `b ~ multi_normal(mu, cov = Phi, dim = N)`, with `mu` estimated. `mu` has a normal prior, its child declaration is this `multi_normal()`, and the mean is affine in `mu` (checked numerically). So the conditional of `mu` is jointly normal: Q = prior precision + Σ C_i′ P_i C_i and b = Σ C_i′ P_i (b_i − c0_i). The elements of the block are correlated, so the whole block is drawn at once (Cholesky). When `mu` appears in the covariance, or its prior is truncated, the planner stops with a message.

```r
growth <- jaba_model({
  mu ~ normal(0, 10, dim = 2)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  psi ~ inv_gamma(2, 1)
  b ~ multi_normal(mu, cov = Phi, dim = N)
  y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi), observed = TRUE)
})
```

A latent regression (the structural part of a SEM) is written with one-dimensional normals and needs no new kind of block: `eta1 ~ normal(0, sqrt(v1), dim = N)` and `eta2 ~ normal(beta * eta1, sqrt(v2), dim = N)`. `beta` is a normal block (its child declaration is `eta2`), `eta1` is a normal block (its child declarations are `eta2` and the measurement model), and `v1` and `v2` are inverse gamma blocks.

ECM: when the growth factors carry `|> quadrature()`, the CM step of `mu` uses each person's posterior mean E[b_i] (the mean is linear in b, so this is exact), and Phi uses the second moments under the node weights. Adaptive quadrature is used.

When `eta1` and `eta2` of the SEM both carry `|> quadrature()`, ECM integrates them jointly. Each person has a two-dimensional grid. The prior weight of a node is the sum of the log densities of the two prior declarations, of `eta1` and of `eta2` given `eta1`, so it changes with `beta`, `v1` and `v2`. Each row may read the integrated variables of one person only. The adaptive grid finds each person's conditional mode and Hessian by a general numerical Newton method (evaluated for all persons at once), and needs no conjugate form. A one-dimensional `quadrature()` variable whose prior mean or SD is estimated (for example `theta ~ normal(0, sigma)`) takes the same path.

### Cognitive diagnosis models (DINA, G-DINA, higher-order DINA)

When one row reads the K attributes of a person, `alpha[person, 1:K]`, the planner treats the whole row as one joint discrete block (`discrete_joint`):

- Gibbs: each person is drawn among the 2^K profiles at once.
- ECM: the 2^K profiles are the nodes. Together with a continuous `quadrature()` variable (the theta of the higher-order DINA) they form a product grid.

Three more things let the DINA model be used as it is written in jaba.graph (golden model g347):

- A deterministic declaration (`mastery <- prod(alpha[person, ]^Q[item, ])`) is substituted into the expressions that read it.
- A slice index `alpha[person, ]` takes a whole row per data row, and `prod()` and `sum()` work row by row.
- In `prob = m * plogis(a) + (1 - m) * plogis(b)`, when `m` consists of discrete variables and data only, the expression is rewritten as `plogis(m * a + (1 - m) * b)`. The two are equal when `m` is 0 or 1. After compiling, a numerical check confirms that `m` takes only the values 0 and 1, and the fit stops if it does not. After the rewrite `a` and `b` are normal blocks, conjugate through Pólya–Gamma augmentation.

Verified: the ML estimates of DINA and G-DINA (logit) agree with the GDINA package (independent attributes), and the higher-order DINA agrees with the higher-order 2PL of GDINA (GDINA needs a strict convergence criterion).

### Smooth curves

A covariate such as age may have a curved effect on a response, an ability or a speed. `smooth_basis()` of jaba.graph makes the data for the curve (a P-spline). The curve is a straight line plus bends, and the data decide how much it bends.

```r
set.seed(1)
N <- 500
J <- 10
age <- round(runif(N, 6, 18), 1)
theta <- 0.8 * sin((age - 6) / 12 * 1.5 * pi) + rnorm(N)
person <- rep(1:N, J)
item <- rep(1:J, each = N)
y <- rbinom(N * J, 1, plogis(runif(J, 0.8, 1.8)[item] * theta[person] + rnorm(J)[item]))

sm <- smooth_basis(age)                                  # one age per person
model_curve <- jaba_model({
  a ~ lognormal(0, 0.5, dim = J)
  d ~ normal(0, 2, dim = J)
  slope    ~ normal(0, 1)
  curve_sd ~ gamma(2, 2)                                 # typical distance of the curve from a straight line
  w        ~ normal(0, curve_sd, dim = K) |> laplace()   # the bends, integrated out
  curve   <- slope * line + wiggle %*% w
  theta    ~ normal(curve, 1, dim = N) |> quadrature()
  y        ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
})
cm_curve <- cond_model(model_curve, list(y = y, person = person, item = item, N = N, J = J,
  line = sm$line, wiggle = sm$wiggle, K = sm$K))
fit_curve <- cond_ecm(cm_curve)
band <- smooth_curve(fit_curve, sm)
print(head(band, 3), digits = 3)
#>      x  curve    se  lower upper
#> 1 6.00 -0.303 0.270 -0.832 0.227
#> 2 6.12 -0.254 0.247 -0.738 0.230
#> 3 6.24 -0.206 0.225 -0.647 0.234
matplot(band$x, band[c("curve", "lower", "upper")], type = "l", lty = c(1, 2, 2), col = 1, xlab = "age", ylab = "ability")
```

`smooth_curve()` also works on `cond_gibbs()` draws, and there the band is a little wider. `?smooth_basis` shows a curve on a response, one curve per group, and how to choose the priors. `inst/examples/smooth_curve.R` has a complete script.

### Polytomous items (PCM, GPCM, TPPCM, GRM, NRM)

`partial_credit()` of jaba.graph (with `disc` it is the GPCM, with `disc = a[item, ]` the TPPCM), `ordered_logistic()` and `ordered_probit()` (GRM) and `categorical(logit = ...)` (NRM) can all be used.

- When one row reads several steps of the same item (`d[item, ]`), the block is updated by unit: the elements read by one row form a unit (an item). Gibbs proposes the h-th element of every unit at a time (MH), and ECM takes one-dimensional Newton steps coordinate by coordinate.
- `|> fix(values)`: fixed elements are not proposed and do not move (the first category of the NRM is fixed at 0). They do not count as data for the unknown parameters of their prior; `fix(values, as_data = TRUE)` counts them, and every fit prints which was used. `|> ordered(axis = )`: starting cutpoints that are not increasing are replaced by equally spaced ones, the target is −Inf when the order is violated, and forward simulation sorts along `axis`. `tie()` is not supported.
- The log probability of the chosen category is computed in C++ (`.ordinal_loglik_nodes`). When the logits of the NRM are affine in θ, all nodes are computed in one call.
- For the NRM, slopes that are all 0 are a saddle point (θ then affects no response). The default starting values avoid it. Avoid it too when you give `init`.
- For the TPPCM, give the step slopes `lower = 0`. Without it a slope that crosses 0 makes the steps diverge.

### Conditional maximum likelihood and Bayesian CML

For the Rasch family (`partial_credit()` without `disc`, or `bernoulli(logit = theta[person] - ...)`), `cond_model(..., cml = "theta")` removes the ability by conditioning on the total score. `cond_ecm(prior = "ml")` is then CML, with standard errors from the information matrix. `prior = "map"` gives the mode of the conditional likelihood times the prior, and `cond_gibbs()` samples the item parameters from that same posterior (MH, element by element). The step parameters are computed from the model, so the RSM and the LLTM work too. Fix one item parameter with `fix()`. The gradient and the information matrix come from the formulas of the conditional probabilities (`src/cml.cpp`), the optimizer is Newton's method, and with missing responses the persons are grouped by response pattern. When the range of the difficulties is extreme, the computation switches to the log scale with numerical differences.

## Order of one sweep

One sweep draws all discrete blocks first, then the Dirichlet and beta blocks. Next come all MH blocks, whose target is the exact conditional with the augmentation variables integrated out. Then all augmentation variables are drawn, then all normal and multivariate normal blocks, and then all gamma, inverse gamma, Wishart and inverse Wishart blocks. The child declarations of these last blocks are normal likelihoods and need no augmentation variable. With the default `moves = TRUE` the sweep ends with group moves, which shift or rescale a whole vector such as `theta` together with the change of the other parameters that leaves the likelihood the same.

The augmentation variables are drawn after the MH step and do not enter its acceptance probability. So the MH step and the augmentation step together are a valid kernel for the pair (block, augmentation variables), and the whole sweep leaves the posterior invariant.

## ECM

A variable marked with `|> quadrature()` in the model is integrated out by Gauss–Hermite quadrature (Bock and Aitkin, 1981). One normal variable with a known mean and standard deviation has 15 nodes, placed at the posterior of every person. Any other single variable is on a fixed grid with 61 nodes, and more when a person's posterior is narrow. A variable that is normal given the others (speed given ability) is integrated exactly. After the fit the grid is checked, and you get a warning when it is too coarse. A `multi_normal()` variable marked with `|> quadrature()` uses a product grid (9 points per dimension by default, 5 for three or more dimensions). The nodes are m + A z, where A A′ is the prior covariance. When the factor covariance Phi is estimated, the prior weight of a node becomes the multivariate normal density under the current Phi, and the CM step of Phi is the second moment under the node weights (the E(a a′ | w) of McLachlan and Krishnan, 2008, section 5.11). ECM stays monotone. Adaptive quadrature (`adaptive`) is then the default: each person's grid is centred at the conditional mode, scaled by the curvature there, and the fit is repeated until the parameters stop moving.

A categorical variable marked with `|> enumerate()` has its possible values as nodes. The prior weight of a node is its prior (`w`, for example), computed again in every E step.

In both cases the other blocks are estimated by marginal maximum likelihood (`prior = "ml"`) or as a marginal posterior mode (`prior = "map"`). Without an integrated variable, all blocks together go to the joint posterior mode.

Each iteration computes the node weights once and then updates the blocks in the order of the plan.

- Normal block: for a logit child declaration, the Pólya–Gamma mean at the current value, E[ω] = n tanh(η/2)/(2η), gives a quadratic lower bound. The bound touches the logistic log-likelihood at the current value, so this step is MM. For probit the step uses the Albert–Chib latent mean and is EM. A normal child declaration gives an exact quadratic. The solution is clamped to the truncation bounds.
- Gamma block: the expected objective in x is (shape − 1) log x − rate x, and the step takes its mode (shape − 1) / rate (shape / rate under `ml`). An inverse gamma block takes rate / (shape + 1) (rate / shape under `ml`). For a child declaration of the integrated variable, the squared residuals are averaged with the node weights, so this step is exact EM.
- Dirichlet block: the expected counts plus alpha − 1 (nothing added under `ml`), normalized. This is an exact M step.
- Beta block: (a − 1 + expected successes) / (a + b − 2 + expected total) (the expected proportion of successes under `ml`).
- Multivariate normal block (not integrated): the quadratic lower bound of the normal block, solving Q x = b for each person.
- Inverse Wishart block: (Sigma + S) / (nu + n + p + 1) (S / n under `ml`). Wishart block: (nu + n − p − 1) times the posterior scale.
- MH block: Newton steps element by element, each kept only if it raises the expected objective. The number of steps per CM step is `cm_steps` (1 by default). Blocks that share their units, such as the slopes and intercepts of an item, take one joint Newton step.

Every step raises the expected objective, so the marginal objective never goes down. `cond_check_ecm()` checks this.

SQUAREM acceleration is on by default (Varadhan and Roland, 2008, `accelerate = TRUE`). One ECM iteration is a map F. From x, SQUAREM takes two steps, F(x) and F(F(x)), and extrapolates along the differences of the two steps. The extrapolation is done on the unbounded scale of each block's prior support (log or logit; log(w_k / w_K) for a Dirichlet block; the log of the Cholesky diagonal for a covariance matrix), so it cannot leave the support. The extrapolated point is kept only if the objective after one more step is not below that of two plain ECM steps. Otherwise the two plain steps are kept, so the trace of the objective still never goes down. SQUAREM uses only differences of iterates and needs no derivatives. `accelerate = FALSE` gives plain ECM.

Persons with the same posterior are merged by default (`collapse = TRUE`, `R/collapse.R`). This needs exactly one one-dimensional integrated variable and one unit per person. The prior may differ between persons (multiple groups, a latent regression).

- Known slopes, or one slope shared by all items (Rasch, PCM): the total score is a sufficient statistic. Persons with the same items, the same prior and the same total score form one class, whichever items they solved. The item-level rows are merged too, into class × item × response with a count.
- Other models (2PL, GPCM, GRM, NRM): only persons with identical data are merged, as mirt and TAM do.

The E step and the objective are computed once per class and multiplied by the number of persons. The result equals the fit without merging, up to rounding error. `eap`, `psd` and the node weights are expanded back to every person, and `fit$n_patterns` is the number of classes. Models outside this scope (multidimensional integration, enumeration, bifactor, no two persons alike) run on the usual path. A 2PL with 5000 persons and 5 items has only 32 response patterns, and one fit takes 0.41 s instead of 1.05 s.

### Convergence and standard errors

Starting values come from the data. `converged = TRUE` means that the steps have stopped and that the marginal log-likelihood (with the priors, for `"map"`) has no direction left to climb nearby. When the check fails, the fit goes on from a better point, or a warning names the parameters. The likelihood can still have several maxima. `cond_check_ecm(fit)` runs the fit again from random starting values.

`cond_se(fit)` gives standard errors from Louis' information. `method = "sandwich"`, `"xpd"` and `"hessian"` are the other choices. An element without a finite estimate gets `NA` with a warning. This happens with complete separation, or with an item that everybody passes. Elements tied to such an element, and collinear covariates, get `NA` too.

### ML on the boundary

When ML does not converge, `fit$drifting` lists the elements whose steps over the last 20 iterations did not shrink geometrically. This usually means that the ML solution lies on the boundary (the guessing probability of an item going to 0, for example). `prior = "map"` with a weak prior then converges normally.

When the probability of an item goes to 0, ML has no finite maximum on the logit scale, and EM approaches the supremum only at the rate 1/k. There are three ways to handle this.

- `prior = "map"` (the default): a weak prior brings the solution back inside, and the fit converges normally.
- `bounds = list(guess = c(-9.21, 9.21))`: ML within a range (GDINA keeps probabilities in [1e-4, 1 − 1e-4]). Drift is checked every 25 iterations. A drifting element jumps onto the bound, and the jump is accepted only if the objective does not go down. `fit$at_bounds` lists the elements that stop on a bound. This suits a single coordinate that goes to the boundary (the guess and slip of DINA). In the logit parameterization of G-DINA several coefficients go to the boundary together (b0 → −∞, b1 → +∞), a bound on single coordinates does not help, and MAP is the way.
- `newton = TRUE` (the default): an ECME-style line search. Every 25 iterations drift is checked. In the subspace of the drifting elements a Newton direction of the observed-data objective is taken (numerical gradient and Hessian), and the step along it is doubled until the objective stops rising. This also covers the G-DINA case, where several coefficients go to the boundary together. `fit$toward_boundary` lists the elements pushed towards the boundary. Their estimates mean "very large" and are not meaningful numbers.
- With `newton = FALSE` the drift is only reported: `fit$drifting` lists the elements that are still moving steadily.

### Person scores

`cond_scores(fit)` gives one row per person with the posterior mean (EAP) and its standard deviation for each `quadrature()` variable. It takes a fit of `cond_ecm()`, or the draws of `cond_gibbs()`. `cond_reliability(fit)` gives the empirical reliability of these means, var(EAP) / (var(EAP) + mean(SD²)).

After ECM, a model with one one-dimensional latent variable has three more methods: `"wle"` (Warm's weighted likelihood), `"jeffreys"` (the MAP under the Jeffreys prior, which the kits package calls WLE) and `"map"` (the posterior mode under the model's prior). `"wle"` and `"jeffreys"` differ by Σ p l′ l″ / (2I). This term is 0 for Rasch, PCM, GPCM, the logit 2PL, the NRM and the logit GRM, and not 0 for probit.

```r
head(cond_scores(fit_ecm), 3)
#> unit   theta     se
#>    1  -0.182  0.580
#>    2  -0.078  0.575
#>    3  -1.029  0.641
head(cond_scores(fit_ecm, "wle"), 3)
#> unit   theta     se
#>    1  -0.138  0.684
#>    2  -0.012  0.671
#>    3  -1.569  0.955
```

### Comparing models by their draws

`cond_fit_indices(draws)` gives DIC, WAIC and LOO. By default the latent variables marked `quadrature()` or `enumerate()` are integrated out for every draw, so that models with different latent variables can be compared. `anova(draws1, draws2)` puts models in one table, and `loo::loo(draws)` works too. `type = "conditional"` uses the density at the drawn values of the persons. It only compares models with the same latent variables, and it is the only choice for `asymmetric_laplace()` data.

## Steps and callbacks, in the manner of luz

luz fixes the training loop. The user replaces one step of it, or attaches callbacks at fixed points. jaba divides the work in the same way, for teaching and for customizing.

```r
s <- cond_setup(cm, "gibbs")        # or "ecm"; settings of the method go here too, for example prior = "ml"
s                                   # every step of one sweep: its name, its kind, the conditional it draws from
#> jaba setup: one Gibbs sweep, 7 steps
#>  1. a + b  [item]
#>       MH for the two parameters of an item at once, without the augmentation variables:
#>       proposal N(x + G^-1 g, G^-1) from the gradient g of the log conditional and the Fisher
#>       information G at x
#>  2. (augment)  [augment]
#>       augmentation variables given everything: omega ~ Polya-Gamma(size, eta) for logit rows,
#>       z ~ N(eta, 1) truncated by y for probit rows, 1 / v ~ InverseGaussian for asymmetric
#>       Laplace rows
#>  3. a  [normal]
#>       x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 /
#>       sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal
#>       rows enter with 1 / sd^2 in place of omega
#>  4. b  [normal]
#>       x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 /
#>       sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal
#>       rows enter with 1 / sd^2 in place of omega
#>  5. theta  [normal]
#>       x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 /
#>       sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal
#>       rows enter with 1 / sd^2 in place of omega
#>  6. (linked groups)  [link]
#>       one MH step that moves weakly linked groups together with the items they mostly
#>       answered (directions found in burn-in; does nothing in other models)
#>  7. (group moves)  [moves]
#>       shift or rescale a whole vector together with the change of the other parameters that
#>       keeps the likelihood the same; the size of the move is drawn from its exact conditional
#>       (moves = TRUE)
fit <- cond_fit(s, n_iter = 2000, n_burn = 1000)
```

Without your own steps and callbacks, `cond_fit()` gives exactly what `cond_gibbs()` or `cond_ecm()` gives with the same seed, because it runs the same list of steps.

### Replacing a step

A step is a function of `ctx`. It reads the current values from `ctx$values` and writes the new values back. `ctx$data` holds the data and the constants.

```r
# your own Polya-Gamma draw of the 2PL difficulties: eta = c0 + c1 * b with c1 = -a and c0 = a * theta
my_b <- function(ctx) {
  v <- ctx$values; person <- ctx$data$person; item <- ctx$data$item
  a <- v$a[item]
  omega <- cond_draw_pg(1, a * (v$theta[person] - v$b[item]))
  prec <- 1 / 1.5^2 + rowsum(omega * a^2, item)[, 1]
  num <- rowsum(omega * a^2 * v$theta[person] - a * (v$y - 0.5), item)[, 1]
  ctx$values$b <- rnorm(length(prec), num / prec, 1 / sqrt(prec))
}
s2 <- set_step(s, "b", my_b)
set.seed(2)
check <- cond_geweke(s2)            # is the whole sweep still correct?
max(abs(check$z))                   # z statistics of 34 moments
#> [1] 1.805264
```

- Gibbs: your step has to leave the full conditional of its block unchanged (an exact draw, or MH). It runs before the augmentation variables are drawn and does not see them, like the built-in MH blocks. When the step is wrong, the z values of `cond_geweke()` are large.
- `cond_log_conditional(ctx, "b", values)` gives the log full conditional density of every element (up to a constant), so an MH step takes only a few lines.
- ECM: a step computes the new parameters from `ctx$weights` (the posterior weights, units by nodes) and `ctx$nodes`. Check it with `cond_check_ecm()`. With your own CM step, identical persons are not merged and the grid is fixed.
- `add_step()` adds a step and keeps the built-in ones.
- A step that changes the data, changes a length or gives a value that is not finite stops at once with an error that names the step.

### Callbacks

`cond_callback()` is called at six points: `on_fit_begin`, `on_iter_begin`, `on_step_begin`, `on_step_end`, `on_iter_end` and `on_fit_end`.

```r
# watch EM converge: store the difficulties and the objective after every iteration
e <- cond_setup(cm, "ecm", accelerate = FALSE)
fit <- cond_fit(e, callbacks = cond_callback_history())
matplot(fit$records$b, type = "l")

# your own callback: stop early
stop_early <- cond_callback(on_iter_end = function(ctx) if (ctx$iter >= 50) ctx$stop <- TRUE)
fit_50 <- cond_fit(e, callbacks = stop_early)
c(all = fit$iterations, stopped = fit_50$iterations)
#>     all stopped
#>     120      50
```

Values stored with `ctx$log(name, value)` are returned in `fit$records`. The built-in callbacks are `cond_callback_progress()`, `cond_callback_history()`, `cond_callback_loglik()` (the log-likelihood of every sweep) and `cond_callback_person_fit()` (person fit of response times). With `accelerate = TRUE` SQUAREM also runs iterations from extrapolated values, so the objective that a callback sees can go down for a moment. Use `accelerate = FALSE` for teaching.

### What you can customize

- Expressions and link functions: a model can contain any R expression, or a function of your own (`options(jaba.graph.custom_funs = list(f = ...))`, or a function of the calling environment used directly). Forms that the planner does not recognize get MH (Gibbs) and numerical Newton steps (ECM).
- Updates: `set_step()`, `add_step()`, `order_steps()` and `add_move()` (a joint proposal of several variables).
- Watching and controlling a fit: `cond_callback()`.
- New distributions: `cond_distribution()` registers a log density for one number per row with scalar arguments. The package knows nothing about its form, so the parameters involved get MH in Gibbs and numerical Newton steps in ECM. Any other distribution needs a change in the tables of jaba.graph (`dsl_dists`) and jaba (`dist_table`).

## Checks

These checks read only the IR, so they run on any model that can be planned.

| Function | What it checks |
|---|---|
| `cond_check_conditionals()` | For normal, multivariate normal, gamma, inverse gamma, beta, Dirichlet, Wishart and inverse Wishart blocks: whether log q(x) minus the (augmented) full conditional computed directly from the declarations is constant over random points |
| `cond_geweke()` | Whether the moments of forward simulation (generated from the IR) and of the successive-conditional chain agree |
| `cond_sbc()` | Simulation-based calibration: whether the ranks of true values among the draws are uniform, for any fit that returns draws |
| `cond_check_ecm()` | That the objective is monotone, that the gradient is near 0, and that `optim()` started at the solution cannot climb further. Fits again from random starting values. Also the derivative on a bound, the distance between the nodes, a finer grid, the number of rows used, and the merging of persons |

```r
cond_check_conditionals(cm, plan) < 1e-10   # the spread of the difference, per block (about 1e-13 here)
#>     a     b theta a + b
#>  TRUE  TRUE  TRUE  TRUE
cond_check_ecm(fit_ecm, seed = 1)
#> Checks of a cond_ecm() fit (converged = TRUE)
#> check               worst      limit  passed  detail
#> monotone         8.75e-12  -0.000905  TRUE
#> gradient         1.81e-05      0.141  TRUE    largest at a[1]
#> optim_gain       2.27e-13   0.000905  TRUE
#> optim_diff       2.48e-09                     no limit
#> starts           7.84e-12      0.001  TRUE    3 of 3 starts end at the same height
#> bound_gradient          0      0.141  TRUE
#> node_spacing        0.797        1.5  TRUE    posterior sds
#> grid_change      1.73e-07        0.1  TRUE
#> rows_wrong              0          0  TRUE
#> collapse_diff   -7.96e-13   0.000905  TRUE
#> unbounded               0          0  TRUE
#> All checks passed
```

## Speed

- `cond_graph(cm)` prints the declaration graph of the model: which variables each declaration reads (parents) and which declarations read it (children). A deterministic declaration stays in the graph after it is substituted into the expressions, marked `determ (inlined)`.
- The E step of ECM and the CM step of a normal block compute all quadrature nodes at once: the integrated variable gets one more dimension for the nodes, and `v[a, b]` is rewritten as `v[a, b, .q]`. The result equals that of a loop over the nodes (the tests compare to 1e-12). Expressions that are not supported fall back to the loop.
- The row-by-row reduction (`prod(alpha[person, ]^Q[item, ])`) is cached with the values of the variables it reads as the key. It is reused only when the input is the same, so it cannot return a wrong value.
- After all nodes are evaluated at once, the arithmetic of fixed shape runs in C++ (`src/nodes.cpp`): the Pólya–Gamma expected contributions of logit child declarations to normal blocks (fused into one loop; nodes with a posterior weight below 1e-14 are skipped) and the logit likelihood. The expressions themselves are still evaluated in R.
- When the predictor is linear in the integrated variables, normal, logit and `ordered_logistic()` rows have their own kernels (`src/local.cpp`). A normal row needs only the moments of the nodes of its person. A logit row whose predictor moved by less than 0.02 is computed from an expansion around the last full pass. The node placement and the scores for the standard errors use exact derivatives. The tests compare all of them with the general path.
- The samplers and the distribution kernels are in the header-only libjaba, a copy of which is in `src/libjaba`. The `src` of jaba keeps only the element-wise loops and the kernels that stack the nodes.

Seconds on an Apple M4 (R 4.5.3, 2 threads), the better of two runs, on a computer that also did other work. The data are simulated. RT is `rt_model("cross")`, responses and times with an ability and a speed.

| Model | Persons | Items | `cond_ecm(prior = "ml")` | `cond_se()` |
|---|---|---|---|---|
| 2PL | 1000 | 20 | 0.50 | 0.10 |
| 2PL | 5000 | 40 | 6.45 | 1.23 |
| GRM, 4 categories | 1000 | 20 | 0.93 | 0.39 |
| PCM, 4 categories | 1000 | 20 | 0.36 | 0.15 |
| RT | 500 | 10 | 0.95 | 0.17 |
| RT | 1000 | 20 | 2.47 | 0.68 |

Time and memory benchmark: `bench/run.sh <library path> <output tsv>` runs one Rscript per case and records the seconds, the largest R heap (max used of `gc()`) and the largest resident memory of the process (`/usr/bin/time -l`). Benchmark a clean build: delete `src/*.o` first. The object files that `devtools::load_all()` leaves behind are compiled without optimization, and an `R CMD INSTALL` that reuses them is slower.

## Verified results

`bench/readme_numbers.R` prints these numbers. They were measured with 0.11.0 on an Apple M4 (R 4.5.3, 2 threads). The seconds are from one run while the computer was also doing other work, so read them as upper limits. The models and the simulated data are those of `tests/testthat/helper-models.R`.

| Model and data | Fit | Seconds | Check |
|---|---|---|---|
| 2PL, 200 persons, 8 items | 1500 Gibbs sweeps | 2.45 | |
| CFA, 300 persons, 6 items, two factors | 600 Gibbs sweeps | 0.81 | |
| 2PL, 500 persons, 10 items, 41 nodes | ECM, 168 iterations | 0.67 | largest gradient 1.5e-3, `optim()` climbs 8.7e-8 further |
| the same | SQUAREM, 22 iterations, 40 ECM steps | 0.27 | largest gradient 1.3e-3, `optim()` climbs 1.7e-9 further |
| Two-dimensional 2PL, 81 nodes | SQUAREM | 0.30 | largest gradient 1.5e-4, `optim()` climbs 4.9e-9 further |
| LCA, 200 persons, 6 items, 2 classes | SQUAREM, 8 iterations, 15 steps | 0.08 | `p` within 3.6e-9 of an EM written by hand |
| CFA by ML, one marker item per factor | adaptive quadrature, 5 points per dimension | 1.67 | log-likelihood −2398.6213, the same as lavaan's |
| Growth curve, 200 persons, 4 occasions | the same | 0.82 | −1013.0896, the same as lavaan's |
| SEM, 300 persons, 6 items | joint integration of both factors | 0.58 | −2270.7202 and beta 0.5492, the same as lavaan's |

The samplers are tested against their priors with `cond_geweke()` (set `JABA_COND_LONG=true` to run those tests). The Rasch model with an estimated SD of `theta` agrees with `lme4::glmer(nAGQ = 21)`:

```r
set.seed(3)
N <- 300
J <- 8
theta_true <- rnorm(N, 0, 1.3)
b_true <- seq(-1.5, 1.5, length.out = J)
person <- rep(seq_len(N), J)
item <- rep(seq_len(J), each = N)
rasch_data <- list(y = rbinom(N * J, 1, plogis(theta_true[person] - b_true[item])),
  person = person, item = item, N = N, J = J)

rasch <- jaba_model({
  b ~ normal(0, 3, dim = J)
  sigma ~ gamma(2, 1)
  theta ~ normal(0, sigma, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
fit_rasch <- cond_ecm(cond_model(rasch, rasch_data), prior = "ml", tol = 1e-10)
sprintf("%.4f", logLik(fit_rasch))
#> [1] "-1381.3505"
# glmer warns here that its gradient check failed (max|grad| = 0.015)
fit_glmer <- suppressWarnings(lme4::glmer(y ~ 0 + item + (1 | person), family = binomial, nAGQ = 21,
  data = data.frame(y = rasch_data$y, item = factor(item), person = factor(person))))
sprintf("%.4f", logLik(fit_glmer))
#> [1] "-1381.3507"
c(jaba = fit_rasch$values$sigma, glmer = sqrt(lme4::VarCorr(fit_glmer)$person[1]))   # SD of theta
#>     jaba    glmer
#> 1.247686 1.247844
```

## Tests

The tests are in `tests/testthat/`. Some of them compare with other packages (mirt, TAM, lavaan, lme4, GDINA and others) and are skipped when the package is not installed. `JABA_COND_LONG=true` adds the long tests.

## Known limitations

- A variable can be defined by one declaration only. A second definition is rejected when `cond_model()` translates the model (`jaba_model: defined more than once`).
- ECM for a mixture model needs asymmetric starting values from you (for two classes, one high and one low `p`, for example). Symmetric starting values stop at the point where the classes are identical (2-class LCA, 150 persons, 6 items: the mean of `p` is 0.44 in both classes). `cond_ecm()` then warns and gives `converged = FALSE`, and it names the classes when only some of them coincide, but it does not choose other starting values itself. `cond_gibbs()` does nothing about label switching. `fit(graph, gibbs())` puts the chains on one labelling when the relabelled model has the same posterior (`align = TRUE`).
- The chains of `cond_gibbs(chains = )` run one after another, not in parallel. The random starting values are near the values of the model, not in every mode of the posterior.
- A model that is not identified is not stopped when it is fitted. `cond_se()` marks the elements that are not identified as `NA`, and you have to look at them.
- The default grid is a product grid, so in high dimension the number of nodes is the number of points per dimension to the power D. (`n_nodes = "stroud7"` gives a smaller grid for a 3- to 6-dimensional `multi_normal()` variable. It is coarse without adaptation and is not the default. Bifactor models are reduced in dimension automatically.) Without integration ECM finds the joint posterior mode, and the Phi of a CFA shrinks towards 0 (diagonal about 0.03 with N = 100). This is the degeneracy of the joint mode of a hierarchical model, not marginal ML, so mark the factors with `quadrature()` to estimate Phi.
- Adaptive quadrature changes the grid between phases, and the objective becomes another numerical approximation. So monotonicity is guaranteed within a phase only. An `enumerate()` variable has to be categorical or Bernoulli. ECM stops for a categorical variable that is not summed out.
- Growth curves and SEM use the centred parameterization. With a very vague prior (for example `mu ~ normal(0, 10)`) and few persons, the means and the latent variables move together and the chain mixes slowly.
- When the ML estimate does not exist (parameters running to the boundary, for example), SQUAREM does not help: most extrapolations are rejected, and each iteration costs one more ECM step.

## Sources

The C++ samplers (Pólya–Gamma, truncated normal, inverse Gaussian, elementary symmetric functions, and ordinal log-likelihoods) are vendored directly under `src/libjaba/`. The Pólya–Gamma sampler is translated from the Julia package PolyaGammaSamplers.jl (MIT), which in turn follows BayesLogit. The pure C++ `pnorm` and `qnorm` are ported from R's nmath. Full notices are in [inst/COPYRIGHTS](inst/COPYRIGHTS).

## Citation

There is no paper yet. `citation("jaba")` gives the entry for the package:

```r
citation("jaba")
#> To cite the jaba package in publications use:
#>
#>   Tsai J (2026). _jaba: Conditional Updates (Gibbs and ECM) Planned
#>   from the jaba.graph Graph_. R package version 0.12.0.
#>
#> A BibTeX entry for LaTeX users is
#>
#>   @Manual{,
#>     title = {{jaba}: Conditional Updates (Gibbs and ECM) Planned from the jaba.graph Graph},
#>     author = {Jie-Wen Tsai},
#>     year = {2026},
#>     note = {R package version 0.12.0},
#>   }
```

## License

jaba is free software under the GNU General Public License, version 3 or later (GPL (>= 3)); see [LICENSE.md](LICENSE.md). Copyright (C) 2026 Jie-Wen Tsai.

The vendored C++ kernels in `src/libjaba/` include parts adapted from R's nmath, PolyaGammaSamplers.jl, and BayesLogit; full notices are in [inst/COPYRIGHTS](inst/COPYRIGHTS). jaba also calls, but does not include, Rcpp, RcppArmadillo, and RcppParallel.
