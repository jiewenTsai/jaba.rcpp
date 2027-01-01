# jaba.graph::register_distribution(): the engines use the registered distributions

register_test_dists <- function() {
  jaba.graph::register_distribution("t_gumbel", c("mu", "beta"),
    log_prob = function(x, mu, beta) {
      z <- (x - mu) / beta
      -z - exp(-z) - log(beta)
    },
    random = function(n, mu, beta) mu - beta * log(-log(stats::runif(n))), init = function(mu, beta) mu)
  jaba.graph::register_distribution("t_logistic", c("mu", "s"), log_prob = function(x, mu, s) stats::dlogis(x, mu, s, log = TRUE),
    random = function(n, mu, s) stats::rlogis(n, mu, s), init = function(mu, s) mu)
}

test_that("a registered copy of a built-in distribution gives the same fit", {
  register_test_dists()
  set.seed(1)
  g <- rep(1:3, each = 60)
  d <- list(y = stats::rlogis(180, c(-1, 0, 1)[g], 0.8), g = g, G = 3)
  a <- cond_ecm(cond_model(jaba.graph::jaba_model({
    m ~ normal(0, 5, dim = G)
    s ~ gamma(2, 2)
    y ~ logistic(m[g], s, observed = TRUE)
  }), d))
  b <- cond_ecm(cond_model(jaba.graph::jaba_model({
    m ~ normal(0, 5, dim = G)
    s ~ gamma(2, 2)
    y ~ t_logistic(m[g], s, observed = TRUE)
  }), d))
  expect_equal(b$values$m, a$values$m, tolerance = 1e-6)
  expect_equal(b$values$s, a$values$s, tolerance = 1e-6)
  expect_equal(tail(b$objective, 1), tail(a$objective, 1))
})

test_that("a new distribution: ECM finds the ML estimate, Gibbs agrees, and it can be a prior", {
  register_test_dists()
  set.seed(2)
  g <- rep(1:3, each = 80)
  y <- c(-1, 0, 1)[g] - 0.7 * log(-log(stats::runif(240)))
  d <- list(y = y, g = g, G = 3)
  cm <- cond_model(jaba.graph::jaba_model({
    m ~ normal(0, 5, dim = G)
    s ~ gamma(2, 2)
    y ~ t_gumbel(m[g], s, observed = TRUE)
  }), d)
  fit <- cond_ecm(cm, prior = "ml")
  nll <- function(p) {
    z <- (y - p[g]) / exp(p[4])
    -sum(-z - exp(-z) - p[4])
  }
  o <- stats::optim(c(0, 0, 0, 0), nll, method = "BFGS", control = list(reltol = 1e-12))
  expect_equal(fit$values$m, o$par[1:3], tolerance = 1e-3)
  expect_equal(fit$values$s, exp(o$par[4]), tolerance = 1e-3)
  set.seed(3)
  gb <- cond_gibbs(cm, n_iter = 1500, n_burn = 500)
  expect_lt(max(abs(colMeans(gb$draws)[1:3] - fit$values$m)), 0.1)
  cm2 <- cond_model(jaba.graph::jaba_model({
    b ~ t_gumbel(0, 1, dim = G)
    y ~ normal(b[g], 1, observed = TRUE)
  }), d)
  expect_equal(cond_plan(cm2)$b$update, "mh")
  expect_true(all(is.finite(cond_ecm(cm2)$values$b)))
})

test_that("a distribution without `random` can be fitted but not simulated", {
  jaba.graph::register_distribution("t_norand", "mu", \(x, mu) stats::dnorm(x, mu, 1, log = TRUE))
  cm <- cond_model(jaba.graph::jaba_model({
    m ~ normal(0, 1)
    y ~ t_norand(m, observed = TRUE)
  }), list(y = c(0.1, -0.2, 0.3)))
  expect_equal(cond_ecm(cm)$values$m, 0.05, tolerance = 1e-5)
  expect_error(simulate_values(cm, cm$values), "without `random`")
})

test_that("a registered distribution that states location and scale is fitted exactly as the built-in one, in ecm() and gibbs()", {
  jaba.graph::register_distribution("t_same", c("mu", "s"), \(x, mu, s) stats::dlogis(x, mu, s, log = TRUE),
    random = \(n, mu, s) stats::rlogis(n, mu, s), init = \(mu, s) mu, location = "mu", scale = "s")
  jaba.graph::register_distribution("t_weibull", c("shape", "scale"), \(x, shape, scale) dist_table$dweib$logd(x, list(shape = shape, scale = scale)),
    support = c(0, Inf), init = \(shape, scale) scale * log(2)^(1 / shape))
  set.seed(1)
  # Another unit of the data: the size of a step follows from location and scale
  d <- list(g = rep(1:3, each = 30), G = 3)
  d$y <- 1e6 * stats::rlogis(90, c(-1, 0, 1)[d$g], 0.8)
  fits <- lapply(list(
    jaba.graph::jaba_model({
      m ~ logistic(0, 1e7, dim = G)
      s ~ weibull(1, 1e6)
      y ~ logistic(m[g], s, observed = TRUE)
    }),
    jaba.graph::jaba_model({
      m ~ t_same(0, 1e7, dim = G)
      s ~ t_weibull(1, 1e6)
      y ~ t_same(m[g], s, observed = TRUE)
    })), \(m) {
    graph <- jaba.graph::jaba_graph(m, d)
    set.seed(2)
    list(ecm = suppressMessages(jaba.graph::fit(graph |> jaba.graph::profile_out(m), ecm())),
      gibbs = suppressMessages(jaba.graph::fit(graph, gibbs(draws = 50, warmup = 50, chains = 1))))
  })
  expect_identical(coef(fits[[2]]$ecm), coef(fits[[1]]$ecm))
  expect_identical(fits[[2]]$gibbs$draws, fits[[1]]$gibbs$draws)
})

test_that("a registered distribution is checked as a built-in one", {
  jaba.graph::register_distribution("t_count", "lambda", \(x, lambda) stats::dpois(x, lambda, log = TRUE), support = c(0, Inf), discrete = TRUE)
  jaba.graph::register_distribution("t_pos", "r", \(x, r) stats::dexp(x, r, log = TRUE), support = c(0, Inf), init = \(r) 1 / r)
  expect_error(cond_model(jaba.graph::jaba_model({
    k ~ t_count(3)
    y ~ normal(k, 1, observed = TRUE)
  }), list(y = c(1, 2))), "`k`: t_count\\(\\) for an unknown is not available.*categorical\\(\\)")
  count <- jaba.graph::jaba_model({
    a ~ gamma(1, 1)
    y ~ t_count(a, observed = TRUE)
  })
  expect_error(cond_model(count, list(y = c(1, 2.5))), "non-integer values \\(first at element 2: 2.5\\)")
  expect_error(cond_model(count, list(y = c(1, -2))), "values below 0")
  expect_equal(cond_ecm(cond_model(count, list(y = c(1, 2, 3))), prior = "ml")$values$a, 2, tolerance = 1e-5)
  expect_error(cond_model(jaba.graph::jaba_model({
    a ~ t_pos(1)
    y ~ normal(a, 1, observed = TRUE)
  }), list(y = c(1, 2)), inits = list(a = -1)), "the starting value of `a` is -1, outside its range from 0 to Inf")
})

test_that("an unknown count with an upper limit gets the advice for one class per value", {
  jaba.graph::register_distribution("t_upto2", "p", \(x, p) stats::dbinom(x, 2, p, log = TRUE), support = c(0, 2), discrete = TRUE)
  m <- jaba.graph::jaba_model({
    k ~ t_upto2(.4)
    y ~ normal(k, 1, observed = TRUE)
  })
  expect_error(jaba.graph::fit(jaba.graph::jaba_graph(m, list(y = .3)), gibbs(draws = 10, warmup = 10)), "one class per value")
})
