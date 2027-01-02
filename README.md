# jaba.rcpp

English | [繁體中文](README.zh-TW.md)

jaba reads a model written with `jaba_model()`, decides how each block of parameters is updated, and runs a Gibbs sampler or an ECM algorithm from that one plan. Both are methods for `fit()` of jaba.graph: `fit(g, ecm())` and `fit(g, gibbs())`. You write the model. You do not derive the full conditional distributions by hand.

Version: 0.12.0. See [NEWS.md](NEWS.md) for the changes in each version.

Status: under development. The interface may still change, the package is not on CRAN, and there is no paper describing it yet. Results checked against other software are under [Verified results](#verified-results), and the limits under [Known limitations](#known-limitations).

## Terms

| Word here | Textbook term |
|---|---|
| declaration | One statement of the model: a prior (`b ~ normal(0, 1.5, dim = J)`) or a likelihood (`y ~ bernoulli(...)`) |
| block | The parameters of one declared variable, updated together (all item slopes `a`, for example): a block of a blocked Gibbs sampler |
| child declaration | A statement that reads the block, so a factor of its full conditional distribution |
| plan, update | The form of the full conditional chosen for each block: a conjugate draw (normal, gamma, ...) or Metropolis–Hastings (MH) |
| augmentation variable | The auxiliary variable of data augmentation: Pólya–Gamma for a logit link, the latent normal response of Albert and Chib for a probit link |
| sweep | One Gibbs iteration over all blocks |
| integrated variable | A latent variable or random effect that `integrate_out()` removes: theta in IRT, the factors in CFA, the random effects of a mixed model, the class of a latent class model |
| node | Quadrature point |
| unit | The level that carries the latent variable: a person, a subject, a cluster |
| `ecm("ml")` | Marginal maximum likelihood (MML), the estimator of mirt, lavaan and lme4 |
| `ecm("map")` | Posterior mode (Bayes modal estimation): the priors of the parameters stay in the objective |
| ECM, CM step | Expectation conditional maximization: EM whose M step is one conditional maximization per block |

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
| **[pyjaba](https://github.com/jiewenTsai/pyjaba)** | Python | Standalone float64 PyTorch + SciPy 3-layer GLLVAM & MADL inference engine (`variational`), `jaba.graph`-compatible DSL, native `torch.nn.Module` API, and 5 extension registries. |
| **[jaba.torch](https://github.com/jiewenTsai/jaba.torch)** | R | Thin R bridge (`cmdstanr`-style) running a fork-safe persistent Python worker synced from `pyjaba` (`variational()`). |
| **[jaba.nuts](https://github.com/jiewenTsai/jaba.nuts)** | R | Writes a `jaba_graph()` as a Stan program (`stan_code()`) and samples it with CmdStan: `nuts()`. |
| **[jaba.rcpp](https://github.com/jiewenTsai/jaba.rcpp)** | R / Rcpp | **This package.** `ecm()` (posterior mode, marginal or conditional maximum likelihood) and `gibbs()` in C++. |
| **[jw.tutor](https://github.com/jiewenTsai/jw.tutor)** | R | Tutorials for `jaba` in English and in Chinese. |

## Quick start

All code in this README runs from top to bottom in one session. The notes that `fit()` prints are left out here. The data are a simulated 2PL (200 persons, 8 items) in long format, one row per response.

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
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
})
g <- jaba_graph(model, data)

f <- fit(g |> integrate_out(theta), ecm())      # posterior mode, with the ability integrated out
f
#> jaba ECM (map): 16 iterations, converged = TRUE, objective = -904.468572
#> Nodes: theta 15; placed for every person, 2 times
#> SQUAREM: 30 ECM steps, 14 of 14 extrapolations accepted
#> E-step on 80 response patterns of 200 persons
print(summary(f), digits = 3)                   # estimates, standard errors, intervals
#> Posterior mode, 95% intervals
#> par   estimate     sd   lower   upper       z       p
#> a[1]     1.340  0.313   0.847   2.119
#> a[2]     0.780  0.196   0.477   1.276
#> a[3]     1.422  0.277   0.971   2.085
#> a[4]     1.597  0.297   1.109   2.300
#> a[5]     1.010  0.231   0.645   1.580
#> a[6]     0.998  0.232   0.633   1.573
#> a[7]     0.872  0.218   0.535   1.423
#> a[8]     1.259  0.258   0.843   1.880
#> b[1]    -1.989  0.337  -2.650  -1.328  -5.899  <0.001
#> b[2]     2.735  0.590   1.578   3.891   4.634  <0.001
#> b[3]     0.568  0.154   0.266   0.871   3.687  <0.001
#> b[4]     0.304  0.133   0.042   0.565   2.278   0.023
#> b[5]     0.183  0.172  -0.154   0.520   1.063   0.288
#> b[6]     0.479  0.190   0.107   0.850   2.525   0.012
#> b[7]    -0.140  0.189  -0.511   0.230  -0.742   0.458
#> b[8]     0.543  0.165   0.219   0.866   3.286   0.001
#> The standard errors, z and p include the priors.
logLik(f)
#> 'log Lik.' -887.9257 (df=16)
head(predict(f, type = "theta"), 3)             # person scores: posterior mean and SD
#>                 mean        sd
#> theta[1] -0.18159920 0.5801474
#> theta[2] -0.07756042 0.5752862
#> theta[3] -1.02886874 0.6413157
reliability(f)
#>     theta
#> 0.6449868

set.seed(1)
s <- fit(g, gibbs(draws = 1000, warmup = 500))  # four chains
print(summary(s, pars = "a"), digits = 3)
#> Posterior mean, 95% intervals
#> par   estimate     sd  lower  upper  median  ess_bulk  ess_tail   rhat
#> a[1]     1.327  0.313  0.756  1.972   1.311  1367.321  1751.949  1.003
#> a[2]     0.793  0.194  0.468  1.220   0.776  1839.754  1965.805  1.002
#> a[3]     1.423  0.292  0.904  2.042   1.406   985.628  1581.138  1.004
#> a[4]     1.593  0.297  1.036  2.190   1.577  1128.346  1875.002  1.001
#> a[5]     1.001  0.236  0.564  1.485   0.990  1307.871  2069.571  1.004
#> a[6]     0.990  0.241  0.562  1.504   0.977  1120.514  1882.661  1.001
#> a[7]     0.858  0.229  0.430  1.351   0.845  1129.108  2130.207  1.001
#> a[8]     1.253  0.269  0.756  1.828   1.244  1195.123  1941.622  1.001
```

`ecm("map")` (the default) finds a posterior mode. `logLik()` then gives the log-likelihood at the mode, without the priors, and `AIC()` and `BIC()` use it. `ecm("ml")` maximizes the likelihood itself. In these data the second item hardly depends on the ability, and maximum likelihood gives it an extreme difficulty:

```r
f_ml <- fit(g |> integrate_out(theta), ecm("ml"))
c(map = coef(f)[["b[2]"]], ml = coef(f_ml)[["b[2]"]])
#>      map       ml
#> 2.734537 5.509149
```

`fit(g, gibbs(init = f))` starts the chains at a fit. `fit(g |> integrate_out(theta), gibbs())` draws from the same posterior. `loo::loo()` then knows that `theta` belongs to the persons and integrates over it.

The four chains start at different points. An R-hat close to 1 says that they agree; a common rule asks for less than 1.01 and at least 400 effective draws. When the chains end in different places, `fit()` says which chains are where; `gibbs(init = f)` then starts all of them near a fit. When a relabelling of the classes, or a change of all signs, gives the same posterior, the chains are put on one labelling (`align = TRUE`).

## What works on a fit

| Task | Function |
|---|---|
| Estimates and standard errors | `summary()`, `coef()`, `confint()`, `vcov(f, method = )`: Louis' information, a numerical Hessian, the cross-product or the sandwich |
| How every variable is updated | `f$plan` |
| Plot of the estimates or of the trace | `plot(f)`, `plot(f, "trace")` |
| One row per item | `as.data.frame(summary(f), wide = TRUE)` |
| Person scores, classes, expected responses | `predict()` (jaba.graph) |
| Reliability, person fit, new data from the fit | `reliability()`, `person_fit()`, `simulate()` (jaba.graph) |
| Compare models after `ecm()` | `anova()`, `AIC()`, `BIC()` (jaba.graph) |
| Compare models after `gibbs()` or `nuts()` | `loo::loo()`, `loo::waic()`, `loo::loo_compare()` |
| Convergence of the chains | `summary(s)`, or `posterior::as_draws(s)` and the functions of posterior; `coda::as.mcmc.list(s)` |
| Do parameters depend on a variable of the persons (DIF)? | `strucchange::sctest()` on a fit with `ecm("ml")` |
| Robust and clustered standard errors | `sandwich::sandwich()`, `sandwich::vcovCL()` |
| Data from a wide or long table | `jaba_data()` (jaba.graph) |
| Recovery and simulation studies | the package SimDesign |

Supported models: IRT (2PL, probit, PCM, GPCM, GRM, NRM, TPPCM), multiple groups, bifactor, latent class and mixture models, cognitive diagnosis models, CFA, growth curves and SEM, response time models, smooth curves, the Bayesian lasso and spike-and-slab priors. `?ecm` lists the distributions. Multiple groups, bifactor, the lasso and spike-and-slab priors have no section here; their models are in `tests/testthat/` (`test-start.R`, `test-bifactor.R`, `test-lasso.R`, `test-spikeslab.R`).

### A step of your own

One variable of `gibbs()`, or of the M step of `ecm()`, can be updated by a function of yours, in R or in C++ (`Rcpp::sourceCpp()`). The
rest stays as it is. The function gets the present value, its log density and the values of all variables:

```r
slopes <- function(x, target, values) {   # a random walk for log(a), all items at once
  new <- x * exp(rnorm(length(x), 0, 0.4))
  accept <- log(runif(length(x))) < target(new) - target(x) + log(new / x)
  ifelse(accept, new, x)
}
fit(g, gibbs(draw_step = list(a = slopes)))
fit(g |> integrate_out(theta), ecm(m_step = list(a = my_step)))   # my_step returns a better value of a; with |> latent() in the model: fit(g, ecm(...))
```

It must return as many numbers as `x` has. A wrong step gives a wrong posterior without a message, so compare it with the built-in one
first. The same in C++, and an M step: `file.show(system.file("examples", "draw_step.R", package = "jaba.rcpp"))`, and `m_step.R` there.

### Differential item functioning from one fit

`strucchange::sctest()` tests whether the parameters change along a variable of the persons (Merkle and Zeileis, 2013). It needs the scores of the persons at the maximum of the likelihood, and these come from the fit.

```r
rasch <- jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
})
f_rasch <- fit(jaba_graph(rasch, data) |> integrate_out(theta), ecm("ml"))
set.seed(1)
age <- runif(N, 20, 60)
strucchange::sctest(f_rasch, order.by = age, functional = "DM", sandwich = FALSE)$p.value
#> [1] 0.2910322
```

When many persons share a value, use `order.by = ordered(age)` and `functional = "WDMo"`. `inst/examples/score_test.R` has a test for every item.

## Responses and response times

`inst/examples/rt_models.R` has five complete models to copy: responses only, responses and lognormal times, with a covariate for ability and speed, with speed regressed on ability, and with an effect of ability on every log time. Its comments say which line to change for a Rasch model, for times with outliers and for a quantile model. The other scripts there fit published models: testlets, ability with several dimensions, a speed that changes during the test, conditional dependence, and the model of the package LNIRT.

Tutorials, in English and in Chinese, are in the package [jw.tutor](https://github.com/jiewenTsai/jw.tutor).

## How the planner decides

Each estimated variable is one block. A block gets an exact normal draw (`normal`) when all three conditions hold.

1. Its prior is normal. It may be truncated.
2. Every declaration that reads it has a logit, probit or normal likelihood.
3. It enters the linear predictor linearly and does not enter a scale parameter.

Condition 3 is read from the expression: the predictor must have the form `c0 + c1 * x`. So `a`, `b` and `theta` of the 2PL are all normal blocks, and `s` in `theta / s` is not.

A precision block gets an exact gamma draw (`gamma`). The conditions: the prior is an untruncated `gamma(alpha, beta)`, every declaration that reads the block is a normal (or lognormal) likelihood whose mean does not contain the block, and the precision `1 / sd^2` equals `c * x` with `c` free of the block. Examples are `y ~ normal(mu, 1 / sqrt(tau))` and the hierarchical `beta ~ normal(0, 1 / sqrt(phi))`. This too is read from the expression. The conditional is Gamma(alpha + n / 2, beta + Σ c r² / 2), where r is the response minus the mean.

A variance block gets an exact inverse gamma draw (`invgamma`). The conditions are the same, with the prior `inv_gamma(alpha, beta)` (Stan's parameterization: beta is a scale) and `sd^2 = c * x`, as in `y ~ normal(mu, sqrt(s2))`. The conditional is InvGamma(alpha + n / 2, beta + Σ r² / (2 c)). A standard deviation or variance with a `half_t()` or `half_t_var()` prior is drawn exactly too, through a mixture of inverse gamma distributions. A standard deviation with another prior (`sigma ~ half_normal(1)` with `normal(mu, sigma)`) gets MH.

Three more things are drawn together or exactly. The coefficients in `X %*% beta` are one vector. The rows of `asymmetric_laplace()` data become normal rows given one more latent variable. The slope and the difficulty of an item are also proposed together, because they are strongly correlated.

Every other block gets Metropolis–Hastings (`mh`). The proposals are made on the log or logit scale of the prior's support, with the Jacobian. `gibbs(control = list(mh = "rw"))` is a random walk with one proposal per element. During burn-in the step size is tuned every 50 sweeps towards an acceptance rate of 0.44. The default, `mh = "newton"`, proposes the elements of a unit together (an item's slope and cutpoints, for example) from a normal approximation whose curvature is learned during burn-in, and uses the random walk in every fifth sweep. With fewer than 200 burn-in sweeps it is the random walk throughout.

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
- `beta`: `p ~ beta(a, b)` without truncation, and every declaration that reads it is `bernoulli(p = p[...])` or `binomial` with the element itself as the probability. The conditional is Beta(a + successes, b + failures). A probability that is not the element itself, such as `0.2 + 0.6 * g`, gets MH.

Tested models:

```r
# latent classes
lca <- jaba_model({
  w ~ dirichlet(rep(1, K))
  p ~ beta(1, 1, dim = c(J, K))
  cls ~ categorical(w, dim = N)
  y ~ bernoulli(p = p[item, cls[person]]) |> manifest()
})

# normal mixture
gmm <- jaba_model({
  w ~ dirichlet(rep(2, K))
  mu ~ normal(0, 5, dim = K)
  s2 ~ inv_gamma(3, 2)
  z ~ categorical(w, dim = N)
  x ~ normal(mu[z], sqrt(s2)) |> manifest()
})

# binary attributes (the skeleton of DINA, with guessing and slipping fixed)
skeleton <- jaba_model({
  pa ~ beta(2, 2, dim = J)
  al ~ bernoulli(pa, dim = c(N, J))
  y ~ bernoulli(p = 0.2 + 0.6 * al[person, item]) |> manifest()
})
```

`fit(g |> integrate_out(cls), ecm())` sums the classes out. Give it `start` values that differ between the classes.

### CFA and multidimensional theta

A `multi_normal()` variable is planned as `mvnormal`. Each row (each person) is a D-dimensional vector. The declarations that read it may be logit, probit or normal. Each row of such a declaration may read elements of one person only, and the linear predictor must be affine in that person's vector: η = c0 + c′x_i. c may have several nonzero elements, so cross-loadings and multidimensional IRT (a1 θ1 + a2 θ2) are covered. c0 and c are read from the expression. Each person's conditional is multivariate normal with Q_i = P0 + Σ h c c′ and b_i = P0 m + Σ c t, where h and t are the terms of the table for normal blocks.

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
  y ~ normal(nu[item] + lam[item] * eta[person, fac[item]], sqrt(psi[item])) |> manifest()
})
```

The plan: `lam` and `nu` are normal, `psi` is invgamma, `Phi` is invwishart and `eta` is mvnormal.

For maximum likelihood, integrate the factors out. The block below fixes the loading of one marker item per factor at 1 (`mk`), as lavaan does, and compares the fit with `lavaan::cfa()`. The data are simulated: 300 persons, 6 items, two factors with correlation 0.5.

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
  eta ~ multi_normal(zero, cov = Phi, dim = N)
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) * eta[person, fac[item]],
    sqrt(psi[item])) |> manifest()
})
fit_cfa <- fit(jaba_graph(cfa_ml, cfa_data) |> integrate_out(eta), ecm("ml", quadrature(5), control = list(tol = 1e-9)))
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

The person intercepts and slopes of a growth curve are written as `b ~ multi_normal(mu, cov = Phi, dim = N)`, with `mu` estimated. `mu` has a normal prior, its child declaration is this `multi_normal()`, and the mean is affine in `mu`. So the conditional of `mu` is jointly normal: Q = prior precision + Σ C_i′ P_i C_i and b = Σ C_i′ P_i (b_i − c0_i). The elements of the block are correlated, so the whole block is drawn at once (Cholesky). When `mu` appears in the covariance, or its prior is truncated, the planner stops with a message.

```r
growth <- jaba_model({
  mu ~ normal(0, 10, dim = 2)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  psi ~ inv_gamma(2, 1)
  b ~ multi_normal(mu, cov = Phi, dim = N)
  y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi)) |> manifest()
})
```

A latent regression (the structural part of a SEM) is written with one-dimensional normals and needs no new kind of block: `eta1 ~ normal(0, sqrt(v1), dim = N)` and `eta2 ~ normal(beta * eta1, sqrt(v2), dim = N)`. `beta` is a normal block (its child declaration is `eta2`), `eta1` is a normal block (its child declarations are `eta2` and the measurement model), and `v1` and `v2` are inverse gamma blocks.

ECM: when the growth factors are integrated out, the CM step of `mu` uses each person's posterior mean E[b_i] (the mean is linear in b, so this is exact), and Phi uses the second moments under the node weights. Adaptive quadrature is used.

When `eta1` and `eta2` of the SEM are both integrated out, ECM integrates them jointly. Each person has a two-dimensional grid. The prior weight of a node is the sum of the log densities of the two prior declarations, of `eta1` and of `eta2` given `eta1`, so it changes with `beta`, `v1` and `v2`. Each row may read the integrated variables of one person only. The adaptive grid finds each person's conditional mode and Hessian by a general numerical Newton method (evaluated for all persons at once), and needs no conjugate form. A one-dimensional integrated variable whose prior mean or SD is estimated (for example `theta ~ normal(0, sigma)`) takes the same path.

### Cognitive diagnosis models (DINA, G-DINA, higher-order DINA)

When one row reads the K attributes of a person, `alpha[person, 1:K]`, the planner treats the whole row as one joint discrete block (`discrete_joint`):

- Gibbs: each person is drawn among the 2^K profiles at once.
- ECM: the 2^K profiles are the nodes. Together with a continuous integrated variable (the theta of the higher-order DINA) they form a product grid.

Three more things let the DINA model be used as it is written in jaba.graph (golden model g347):

- A deterministic declaration (`mastery <- prod(alpha[person, ]^Q[item, ])`) is substituted into the expressions that read it.
- A slice index `alpha[person, ]` takes a whole row per data row, and `prod()` and `sum()` work row by row.
- In `prob = m * plogis(a) + (1 - m) * plogis(b)`, when `m` consists of discrete variables and data only, the expression is rewritten as `plogis(m * a + (1 - m) * b)`. The two are equal when `m` is 0 or 1. The fit stops when `m` can take other values. After the rewrite `a` and `b` are normal blocks, conjugate through Pólya–Gamma augmentation.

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
  w        ~ normal(0, curve_sd, dim = K)                # the bends
  curve   <- slope * line + wiggle %*% w
  theta    ~ normal(curve, 1, dim = N)
  y        ~ bernoulli(logit = a[item] * theta[person] + d[item]) |> manifest()
})
g_curve <- jaba_graph(model_curve, list(y = y, person = person, item = item, N = N, J = J,
  line = sm$line, wiggle = sm$wiggle, K = sm$K))
fit_curve <- fit(g_curve |> integrate_out(w, theta), ecm(integral = list(w = laplace(), theta = quadrature())))
band <- smooth_curve(fit_curve, sm)
print(head(band, 3), digits = 3)
#>      x  curve    se  lower upper
#> 1 6.00 -0.303 0.271 -0.833 0.227
#> 2 6.12 -0.255 0.247 -0.739 0.230
#> 3 6.24 -0.207 0.225 -0.648 0.234
matplot(band$x, band[c("curve", "lower", "upper")], type = "l", lty = c(1, 2, 2), col = 1, xlab = "age", ylab = "ability")
```

`smooth_curve()` also works on the draws of `gibbs()`, and there the band is a little wider. `?smooth_basis` shows a curve on a response, one curve per group, and how to choose the priors. `inst/examples/smooth_curve.R` has a complete script.

### Polytomous items (PCM, GPCM, TPPCM, GRM, NRM)

`partial_credit()` of jaba.graph (with `disc` it is the GPCM, with `disc = a[item, ]` the TPPCM), `ordered_logistic()` and `ordered_probit()` (GRM) and `categorical(logit = ...)` (NRM) can all be used.

- When one row reads several steps of the same item (`d[item, ]`), the block is updated by unit: the elements read by one row form a unit (an item). Gibbs proposes the h-th element of every unit at a time (MH), and ECM takes one-dimensional Newton steps coordinate by coordinate.
- `|> fix(values)`: fixed elements are not proposed and do not move (the first category of the NRM is fixed at 0). They do not count as data for the unknown parameters of their prior; `fix(values, as_data = TRUE)` counts them, and a fit prints which was used when that prior has unknown parameters. `|> ordered(axis = )`: starting cutpoints that are not increasing are replaced by equally spaced ones, the target is −Inf when the order is violated, and forward simulation sorts along `axis`. `tie()` is not supported.
- The log probability of the chosen category is computed in C++ (`.ordinal_loglik_nodes`). When the logits of the NRM are affine in θ, all nodes are computed in one call.
- For the NRM, slopes that are all 0 are a saddle point (θ then affects no response). The default starting values avoid it. Avoid it too when you give `start`.
- For the TPPCM, give the step slopes `lower = 0`. Without it a slope that crosses 0 makes the steps diverge.

### Conditional maximum likelihood and Bayesian CML

For the Rasch family (`partial_credit()` without `disc`, or `bernoulli(logit = theta[person] - ...)`), `fit(g |> condition_out(theta), ecm("ml"))` removes the ability by conditioning on the total score. This is CML, with standard errors from the information matrix. `ecm("map")` gives the mode of the conditional likelihood times the prior, and `gibbs()` samples the item parameters from that same posterior (MH, element by element). The step parameters are computed from the model, so the RSM and the LLTM work too. Fix one item parameter with `fix()`. The gradient and the information matrix come from the formulas of the conditional probabilities (`src/cml.cpp`), the optimizer is Newton's method, and with missing responses the persons are grouped by response pattern. With very many items, or difficulties very far apart, the same formulas are computed on logs; if the likelihood still cannot be used, `ecm()` stops with a message.

## Order of one sweep

One sweep draws all discrete blocks first, then the Dirichlet and beta blocks. Next come all MH blocks, whose target is the exact conditional with the augmentation variables integrated out. Then all augmentation variables are drawn, then all normal and multivariate normal blocks, and then all gamma, inverse gamma, Wishart and inverse Wishart blocks. The child declarations of these last blocks are normal likelihoods and need no augmentation variable. The sweep ends with group moves, which shift or rescale a whole vector such as `theta` together with the change of the other parameters that leaves the likelihood the same.

The augmentation variables are drawn after the MH step and do not enter its acceptance probability. So the MH step and the augmentation step together are a valid kernel for the pair (block, augmentation variables), and the whole sweep leaves the posterior invariant.

## ECM

A continuous variable that is integrated out goes on Gauss–Hermite nodes (Bock and Aitkin, 1981). One normal variable with a known mean and standard deviation has 15 nodes, placed at the posterior of every person. Any other single variable is on a fixed grid with 61 nodes, and more when a person's posterior is narrow. A variable that is normal given the others (speed given ability) is integrated exactly. After the fit the grid is checked, and you get a warning when it is too coarse. A `multi_normal()` variable uses a product grid (9 points per dimension by default, 5 for three or more dimensions). The nodes are m + A z, where A A′ is the prior covariance. When the factor covariance Phi is estimated, the prior weight of a node becomes the multivariate normal density under the current Phi, and the CM step of Phi is the second moment under the node weights (the E(a a′ | w) of McLachlan and Krishnan, 2008, section 5.11). ECM stays monotone. `integral = quadrature()`, nodes for every person, is then the default: each person's grid is centred at the conditional mode, scaled by the curvature there, and the fit is repeated until the parameters stop moving.

A categorical variable that is integrated out has its possible values as nodes. The prior weight of a node is its prior (`w`, for example), computed again in every E step.

In both cases the other blocks are estimated by marginal maximum likelihood (`ecm("ml")`) or as a marginal posterior mode (`ecm("map")`). Without an integrated variable, all blocks together go to the joint posterior mode.

Each iteration computes the node weights once and then updates the blocks in the order of the plan.

- Normal block: for a logit child declaration, the Pólya–Gamma mean at the current value, E[ω] = n tanh(η/2)/(2η), gives a quadratic lower bound. The bound touches the logistic log-likelihood at the current value, so this step is MM. For probit the step uses the Albert–Chib latent mean and is EM. A normal child declaration gives an exact quadratic. The solution is clamped to the truncation bounds.
- Gamma block: the expected objective in x is (shape − 1) log x − rate x, and the step takes its mode (shape − 1) / rate (shape / rate under `ml`). An inverse gamma block takes rate / (shape + 1) (rate / shape under `ml`). For a child declaration of the integrated variable, the squared residuals are averaged with the node weights, so this step is exact EM.
- Dirichlet block: the expected counts plus alpha − 1 (nothing added under `ml`), normalized. This is an exact M step.
- Beta block: (a − 1 + expected successes) / (a + b − 2 + expected total) (the expected proportion of successes under `ml`).
- Multivariate normal block (not integrated): the quadratic lower bound of the normal block, solving Q x = b for each person.
- Inverse Wishart block: (Sigma + S) / (nu + n + p + 1) (S / n under `ml`). Wishart block: (nu + n − p − 1) times the posterior scale.
- MH block: Newton steps element by element, each kept only if it raises the expected objective. The number of steps per CM step is `cm_steps` (1 by default). Blocks that share their units, such as the slopes and intercepts of an item, take one joint Newton step.

Every step raises the expected objective, so the marginal objective never goes down.

SQUAREM acceleration is on by default (Varadhan and Roland, 2008). One ECM iteration is a map F. From x, SQUAREM takes two steps, F(x) and F(F(x)), and extrapolates along the differences of the two steps. The extrapolation is done on the unbounded scale of each block's prior support (log or logit; log(w_k / w_K) for a Dirichlet block; the log of the Cholesky diagonal for a covariance matrix), so it cannot leave the support. The extrapolated point is kept only if the objective after one more step is not below that of two plain ECM steps. Otherwise the two plain steps are kept, so the trace of the objective still never goes down. SQUAREM uses only differences of iterates and needs no derivatives. `control = list(accelerate = FALSE)` gives plain ECM.

Persons with the same posterior are merged by default (`R/collapse.R`). This needs exactly one one-dimensional integrated variable and one unit per person. The prior may differ between persons (multiple groups, a latent regression).

- Known slopes, or one slope shared by all items (Rasch, PCM): the total score is a sufficient statistic. Persons with the same items, the same prior and the same total score form one class, whichever items they solved. The item-level rows are merged too, into class × item × response with a count.
- Other models (2PL, GPCM, GRM, NRM): only persons with identical data are merged, as mirt and TAM do.

The E step and the objective are computed once per class and multiplied by the number of persons. The result equals the fit without merging, up to rounding error. `eap`, `psd` and the node weights are expanded back to every person, and `fit$n_patterns` is the number of classes. Models outside this scope (multidimensional integration, enumeration, bifactor, no two persons alike) run on the usual path. A 2PL with 5000 persons and 5 items has only 32 response patterns, and one fit takes 0.41 s instead of 1.05 s.

### Convergence and standard errors

Starting values come from the data. `converged = TRUE` means that the steps have stopped and that the marginal log-likelihood (with the priors, for `"map"`) has no direction left to climb nearby. When the check fails, the fit goes on from a better point, or a warning names the parameters. The likelihood can still have several maxima. Fit again with other `start` values to see.

`vcov(f)` and `summary(f)` give standard errors from Louis' information. `method = "sandwich"`, `"xpd"` and `"hessian"` are the other choices. An element without a finite estimate gets `NA` with a warning. This happens with complete separation, or with an item that everybody passes. Elements tied to such an element, and collinear covariates, get `NA` too.

### ML on the boundary

When ML does not converge, `fit$drifting` lists the elements whose steps over the last 20 iterations did not shrink geometrically. This usually means that the ML solution lies on the boundary (the guessing probability of an item going to 0, for example). `ecm("map")` with a weak prior then converges normally.

When the probability of an item goes to 0, ML has no finite maximum on the logit scale, and EM approaches the supremum only at the rate 1/k. There are three ways to handle this.

- `ecm("map")` (the default): a weak prior brings the solution back inside, and the fit converges normally.
- `control = list(bounds = list(guess = c(-9.21, 9.21)))`: ML within a range (GDINA keeps probabilities in [1e-4, 1 − 1e-4]). Drift is checked every 25 iterations. A drifting element jumps onto the bound, and the jump is accepted only if the objective does not go down. `fit$at_bounds` lists the elements that stop on a bound. This suits a single coordinate that goes to the boundary (the guess and slip of DINA). In the logit parameterization of G-DINA several coefficients go to the boundary together (b0 → −∞, b1 → +∞), a bound on single coordinates does not help, and MAP is the way.
- `newton = TRUE` (the default): an ECME-style line search. Every 25 iterations drift is checked. In the subspace of the drifting elements a Newton direction of the observed-data objective is taken (numerical gradient and Hessian), and the step along it is doubled until the objective stops rising. This also covers the G-DINA case, where several coefficients go to the boundary together. `fit$toward_boundary` lists the elements pushed towards the boundary. Their estimates mean "very large" and are not meaningful numbers.
- With `newton = FALSE` the drift is only reported: `fit$drifting` lists the elements that are still moving steadily.

### Comparing models by their draws

`loo::loo(s)` and `loo::waic(s)` leave out one person at a time. The graph must say what belongs to the persons: draw from `g |> integrate_out(theta)`. The latent variables are then integrated out for every draw, so that models with different latent variables can be compared (Merkle, Furr and Rabe-Hesketh, 2019). Without `integrate_out()` one response is left out at a time.

## Speed

- The E step of ECM and the CM step of a normal block compute all quadrature nodes at once: the integrated variable gets one more dimension for the nodes, and `v[a, b]` is rewritten as `v[a, b, .q]`. The result equals that of a loop over the nodes (the tests compare to 1e-12). Expressions that are not supported fall back to the loop.
- The row-by-row reduction (`prod(alpha[person, ]^Q[item, ])`) is cached with the values of the variables it reads as the key. It is reused only when the input is the same, so it cannot return a wrong value.
- After all nodes are evaluated at once, the arithmetic of fixed shape runs in C++ (`src/nodes.cpp`): the Pólya–Gamma expected contributions of logit child declarations to normal blocks (fused into one loop; nodes with a posterior weight below 1e-14 are skipped) and the logit likelihood. The expressions themselves are still evaluated in R.
- When the predictor is linear in the integrated variables, normal, logit and `ordered_logistic()` rows have their own kernels (`src/local.cpp`). A normal row needs only the moments of the nodes of its person. A logit row whose predictor moved by less than 0.02 is computed from an expansion around the last full pass. The node placement and the scores for the standard errors use exact derivatives. The tests compare all of them with the general path.
- The samplers and the distribution kernels are in the header-only libjaba, a copy of which is in `src/libjaba`. The `src` of jaba keeps only the element-wise loops and the kernels that stack the nodes.

Seconds on an Apple M4 (R 4.5.3, 2 threads), the better of two runs, on a computer that also did other work. The data are simulated. RT is the model `cross` of `inst/examples/rt_models.R`, responses and times with an ability and a speed.

| Model | Persons | Items | `ecm("ml")` | `vcov()` |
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

The samplers are tested against their priors by the test of Geweke (2004) and by simulation-based calibration (`tests/testthat/`, `bench/sbc/`; set `JABA_COND_LONG=true` to run the long tests). The Rasch model with an estimated SD of `theta` agrees with `lme4::glmer(nAGQ = 21)`:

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

rasch_sd <- jaba_model({
  b ~ normal(0, 3, dim = J)
  sigma ~ gamma(2, 1)
  theta ~ normal(0, sigma, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
})
fit_rasch <- fit(jaba_graph(rasch_sd, rasch_data) |> integrate_out(theta), ecm("ml", control = list(tol = 1e-10)))
sprintf("%.4f", logLik(fit_rasch))
#> [1] "-1381.3505"
# glmer warns here that its gradient check failed (max|grad| = 0.015)
fit_glmer <- suppressWarnings(lme4::glmer(y ~ 0 + item + (1 | person), family = binomial, nAGQ = 21,
  data = data.frame(y = rasch_data$y, item = factor(item), person = factor(person))))
sprintf("%.4f", logLik(fit_glmer))
#> [1] "-1381.3507"
c(jaba = fit_rasch$values$sigma, glmer = sqrt(lme4::VarCorr(fit_glmer)$person[1]))   # SD of theta
#>     jaba    glmer
#> 1.247686 1.247829
```

## Tests

The tests are in `tests/testthat/`. Some of them compare with other packages (mirt, TAM, lavaan, lme4, GDINA and others) and are skipped when the package is not installed. `JABA_COND_LONG=true` adds the long tests.

## Known limitations

- A variable can be defined by one declaration only. A second definition is rejected when `jaba_graph()` translates the model (`jaba_model: defined more than once`).
- ECM for a mixture model needs asymmetric starting values from you (for two classes, one high and one low `p`, for example). Symmetric starting values stop at the point where the classes are identical (2-class LCA, 150 persons, 6 items: the mean of `p` is 0.44 in both classes). `ecm()` then warns and gives `converged = FALSE`, and it names the classes when only some of them coincide, but it does not choose other starting values itself. `gibbs()` puts the chains on one labelling when the relabelled model has the same posterior (`align = TRUE`).
- The chains of `gibbs()` run one after another, not in parallel. The random starting values are near the values of the model, not in every mode of the posterior.
- A model that is not identified is not stopped when it is fitted. `summary()` gives no standard error for the elements that are not identified, and you have to look at them.
- The default grid is a product grid, so in high dimension the number of nodes is the number of points per dimension to the power D. (Bifactor models are reduced in dimension automatically.) Without integration ECM finds the joint posterior mode, and the Phi of a CFA shrinks towards 0 (diagonal about 0.03 with N = 100). This is the degeneracy of the joint mode of a hierarchical model, not marginal ML, so integrate the factors out to estimate Phi.
- Adaptive quadrature changes the grid between phases, and the objective becomes another numerical approximation. So monotonicity is guaranteed within a phase only. ECM stops for a categorical variable that is not summed out.
- Growth curves and SEM use the centred parameterization. With a very vague prior (for example `mu ~ normal(0, 10)`) and few persons, the means and the latent variables move together and the chain mixes slowly.
- When the ML estimate does not exist (parameters running to the boundary, for example), SQUAREM does not help: most extrapolations are rejected, and each iteration costs one more ECM step.

## Sources

The C++ samplers (Pólya–Gamma, truncated normal, inverse Gaussian, elementary symmetric functions, and ordinal log-likelihoods) are vendored directly under `src/libjaba/`. The Pólya–Gamma sampler is translated from the Julia package PolyaGammaSamplers.jl (MIT), which in turn follows BayesLogit. The pure C++ `pnorm` and `qnorm` are ported from R's nmath. Full notices are in [inst/COPYRIGHTS](inst/COPYRIGHTS).

## Citation

There is no paper yet. `citation("jaba.rcpp")` gives the entry for the package:

```r
citation("jaba.rcpp")
#> To cite the jaba.rcpp package in publications use:
#>
#>   Tsai J (2026). _jaba.rcpp: Conditional Updates (Gibbs and ECM) Planned from the
#>   jaba.graph Graph_. R package version 0.12.0.
#>
#> A BibTeX entry for LaTeX users is
#>
#>   @Manual{,
#>     title = {{jaba.rcpp}: Conditional Updates (Gibbs and ECM) Planned from the jaba.graph Graph},
#>     author = {Jie-Wen Tsai},
#>     year = {2026},
#>     note = {R package version 0.12.0},
#>   }
```

## License

jaba is free software under the GNU General Public License, version 3 or later (GPL (>= 3)); see [LICENSE.md](LICENSE.md). Copyright (C) 2026 Jie-Wen Tsai.

The vendored C++ kernels in `src/libjaba/` include parts adapted from R's nmath, PolyaGammaSamplers.jl, and BayesLogit; full notices are in [inst/COPYRIGHTS](inst/COPYRIGHTS). jaba also calls, but does not include, Rcpp, RcppArmadillo, and RcppParallel.
