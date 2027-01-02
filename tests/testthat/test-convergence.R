# Convergence diagnostics and conversion (R/convergence.R, R/convert.R)

ar_draws <- function(n, k, rho = 0.7, shift = 0) {
  x <- replicate(k, as.vector(stats::arima.sim(list(ar = rho), n)))
  as.vector(x + rep(shift * seq_len(k), each = n))
}

test_that("the diagnostics are those of posterior, for every column and every chain", {
  set.seed(1)
  for (n in c(100, 501)) for (k in c(1, 4)) {
    x <- cbind(ar = ar_draws(n, k), shifted = ar_draws(n, k, 0.3, 0.2), cauchy = stats::rcauchy(n * k), anti = ar_draws(n, k, -0.6), step = round(ar_draws(n, k)))
    chain <- rep(seq_len(k), each = n)
    ref <- \(f) unname(apply(x, 2, \(v) f(matrix(v, n))))
    d <- draws_diagnostics(x, chain)
    expect_equal(d$ess_bulk, ref(posterior::ess_bulk))
    expect_equal(d$ess_tail, ref(posterior::ess_tail))
    expect_equal(d$rhat, ref(posterior::rhat))
    d <- draws_diagnostics(x, chain, "classic")
    expect_equal(d$rhat, ref(posterior::rhat_basic))
    expect_equal(d$ess[1], sum(tapply(x[, 1], chain, posterior::ess_basic, split = FALSE)))
  }
})

test_that("summary() picks variables and diagnostics", {
  set.seed(3)
  f <- cond_gibbs(cond_model(model_2pl, sim_2pl(N = 30, J = 4)), n_iter = 100, n_burn = 50, chains = 2)
  expect_equal(summary(f, pars = c("a", "b[2]"))$par, c(paste0("a[", 1:4, "]"), "b[2]"))
  expect_true(all(c("ess_bulk", "ess_tail", "rhat") %in% names(summary(f, pars = "a", diagnostics = "rank"))))
  expect_error(summary(f, pars = "bb"), "no parameter is called `bb`")
})

test_that("coda and posterior get the chains", {
  set.seed(4)
  f <- cond_gibbs(cond_model(model_2pl, sim_2pl(N = 30, J = 4)), n_iter = 60, n_burn = 50, thin = 2, chains = 3, monitor = c("a", "b"))
  if (requireNamespace("coda", quietly = TRUE)) {
    x <- coda::as.mcmc.list(f)
    expect_equal(coda::nchain(x), 3)
    expect_equal(coda::thin(x), 2)
    expect_equal(stats::start(x), 52)
    expect_equal(summary(x)$statistics[, "Mean"], colMeans(f$draws))
  }
  if (requireNamespace("posterior", quietly = TRUE)) {
    f <- jaba.graph::fit(jaba.graph::jaba_graph(model_2pl, sim_2pl(N = 30, J = 4)), gibbs(draws = 30, warmup = 50, chains = 3))
    x <- posterior::as_draws(f)
    expect_equal(posterior::nchains(x), 3)
    expect_equal(posterior::niterations(x), 30)
    expect_equal(posterior::summarise_draws(x, "mean")$mean, unname(colMeans(f$draws)))
  }
})

test_that("a fit with censored answers that was saved can be used in a new session", {
  skip_on_cran()
  set.seed(1)
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 5)
    s ~ half_normal(2)
    y ~ normal(mu, s, observed = TRUE) |> censor(lower = -0.5)
  })
  f <- jaba.graph::fit(jaba.graph::jaba_graph(m, list(y = pmax(rnorm(50), -0.5))), ecm())
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(f, file)
  code <- sprintf("library(jaba.rcpp); cat(sprintf('%%.8f', sum(vcov(readRDS('%s')))))", file)
  out <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)), stdout = TRUE, stderr = FALSE)
  expect_equal(as.numeric(utils::tail(out, 1L)), sum(vcov(f)), tolerance = 1e-6)
})
