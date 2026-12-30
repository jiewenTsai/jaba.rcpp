# The log joint density of the engine against jaba.graph::ir_logjoint(), which has its own table of densities and shares
# no code with the engine. At random values of all unknowns both must give the same number, constants included.

test_that("the log joint density equals the reference for every kind of row", {
  set.seed(20261230)
  N <- 12
  J <- 4
  n <- N * J
  base <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
  yes <- rbinom(n, 1, 0.5)
  ord <- sample(3, n, TRUE)
  count <- rpois(n, 1)
  num <- rnorm(n)
  models <- list(
    "2PL" = list(yes, jaba.graph::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      b ~ normal(0, 1.5, dim = J)
      theta ~ normal(0, 1, dim = N)
      y ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
    })),
    "3PL" = list(yes, jaba.graph::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      b ~ normal(0, 1.5, dim = J)
      g ~ beta(5, 17, dim = J)
      theta ~ normal(0, 1, dim = N)
      y ~ bernoulli(g[item] + (1 - g[item]) * plogis(a[item] * (theta[person] - b[item]))) |> manifest()
    })),
    "probit" = list(yes, jaba.graph::jaba_model({
      b ~ normal(0, 1, dim = J)
      theta ~ normal(0, 1, dim = N)
      y ~ bernoulli(probit = theta[person] - b[item]) |> manifest()
    })),
    "graded response" = list(ord, jaba.graph::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      k ~ normal(0, 2, dim = c(J, 2)) |> ordered(axis = 2)
      theta ~ normal(0, 1, dim = N)
      y ~ ordered_logistic(a[item] * theta[person], k[item, ]) |> manifest()
    })),
    "partial credit" = list(ord, jaba.graph::jaba_model({
      k ~ normal(0, 2, dim = c(J, 2))
      theta ~ normal(0, 1, dim = N)
      y ~ partial_credit(theta[person], k[item, ]) |> manifest()
    })),
    "factor analysis" = list(num, jaba.graph::jaba_model({
      l ~ normal(0, 2, dim = J)
      s ~ half_normal(1, dim = J)
      theta ~ normal(0, 1, dim = N)
      y ~ normal(l[item] * theta[person], s[item]) |> manifest()
    })),
    "hierarchical prior" = list(yes, jaba.graph::jaba_model({
      mu ~ normal(0, 2)
      tau ~ half_normal(1)
      b ~ normal(mu, tau, dim = J)
      theta ~ normal(0, 1, dim = N)
      y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
    })),
    "Poisson" = list(count, jaba.graph::jaba_model({
      b ~ normal(0, 1, dim = J)
      theta ~ normal(0, 1, dim = N)
      y ~ poisson(log = theta[person] + b[item]) |> manifest()
    })),
    "negative binomial" = list(count, jaba.graph::jaba_model({
      b ~ normal(0, 1, dim = J)
      r ~ gamma(2, 1)
      y ~ negative_binomial(mu = exp(b[item]), phi = r) |> manifest()
    })),
    "Student t" = list(num, jaba.graph::jaba_model({
      b ~ normal(0, 1, dim = J)
      s ~ half_normal(1)
      y ~ student_t(4, b[item], s) |> manifest()
    })),
    "truncated prior" = list(num, jaba.graph::jaba_model({
      b ~ normal(1, 1, dim = J, lower = 0, upper = 3)
      y ~ normal(b[item], 1) |> manifest()
    })),
    "inverse gamma" = list(num, jaba.graph::jaba_model({
      b ~ normal(0, 1, dim = J)
      v ~ inv_gamma(2, 1)
      y ~ normal(b[item], sqrt(v)) |> manifest()
    })),
    "latent classes" = list(yes, jaba.graph::jaba_model({
      w ~ dirichlet(c(1, 2))
      p ~ beta(2, 2, dim = c(J, 2))
      z ~ categorical(w, dim = N)
      y ~ bernoulli(p[item, z[person]]) |> manifest()
    })),
    "covariance matrix" = list(num, jaba.graph::jaba_model({
      S ~ inv_wishart(5, V)
      th ~ multi_normal(m0, cov = S, dim = N)
      b ~ normal(0, 1, dim = J)
      y ~ normal(th[person, 1] + 0.5 * th[person, 2] - b[item], 1) |> manifest()
    }))
  )
  # One model for each prior, with arguments that are not the defaults
  model <- jaba.graph::jaba_model
  priors <- alist(
    normal(0.5, 2), lognormal(0.3, 0.7), half_normal(2), student_t(4, 0.5, 2), exponential(1.5), gamma(2, 3), inv_gamma(2, 3),
    beta(2, 5), uniform(-1, 2), double_exponential(0.5, 2), pc_sd(2, 0.05)
  )
  for (p in priors) {
    p$dim <- quote(J)
    rows <- substitute({
      b ~ P
      y ~ normal(b[item], 1) |> manifest()
    }, list(P = p))
    models[[paste("prior", deparse1(p))]] <- list(num, eval(call("model", rows)))
  }
  for (name in names(models)) {
    data <- c(base, list(y = models[[name]][[1]], V = diag(2), m0 = c(0, 0)))
    cm <- suppressMessages(cond_model(models[[name]][[2]], data))
    # The reference reads the model as jaba.graph compiles it, not as the engine rewrites it
    tr <- jaba.graph::dsl_translate(models[[name]][[2]], data)
    ir <- jaba.graph::ir_compile(tr$code, c(data, tr$constants))
    computed <- unlist(lapply(ir$decls, \(d) if (d$type == "determ") d$target))
    unknown <- setdiff(names(ir$vars)[!vapply(ir$vars, `[[`, NA, "data")], computed)
    for (k in 1:3) {
      values <- enforce_fixed(cm, jitter_values(cm, cm$values, include_discrete = TRUE))
      expect_equal(full_logjoint(cm, values), jaba.graph::ir_logjoint(ir, values[unknown]), tolerance = 1e-10, info = name)
    }
  }
})
