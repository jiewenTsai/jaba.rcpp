# 收斂診斷與轉換（R/convergence.R、R/convert.R）

fake_fit <- function(draws, chain) structure(list(draws = draws, chain = chain, n_chains = length(unique(chain))), class = "jaba_cond_gibbs")

ar_draws <- function(n, k, rho = 0.7, shift = 0) {
  x <- replicate(k, as.vector(stats::arima.sim(list(ar = rho), n)))
  as.vector(x + rep(shift * seq_len(k), each = n))
}

test_that("the rank diagnostics are those of posterior", {
  skip_if_not_installed("posterior")
  set.seed(1)
  for (n in c(100, 501)) for (k in c(1, 4)) {
    x <- cbind(ar = ar_draws(n, k), shifted = ar_draws(n, k, 0.3, 0.2), cauchy = stats::rcauchy(n * k), anti = ar_draws(n, k, -0.6), step = round(ar_draws(n, k)))
    d <- jaba.rcpp:::draws_diagnostics(x, rep(seq_len(k), each = n))
    ref <- \(f) unname(apply(x, 2, \(v) f(matrix(v, n))))
    expect_equal(d$ess_bulk, ref(posterior::ess_bulk), tolerance = 1e-8)
    # posterior before 1.8.0 used <= for the upper tail, so compare the lower tails of x and -x
    low <- \(v) posterior::ess_quantile(v, 0.05, names = FALSE)
    expect_equal(d$ess_tail, ref(\(v) min(low(v), low(-v))), tolerance = 1e-8)
    if (utils::packageVersion("posterior") >= "1.8.0") expect_equal(d$ess_tail, ref(posterior::ess_tail), tolerance = 1e-8)
    expect_equal(d$rhat, ref(posterior::rhat), tolerance = 1e-8)
  }
})

test_that("the effective sample size of a very long chain is a number", {
  set.seed(1)
  expect_equal(jaba.rcpp:::mcmc_ess(stats::rnorm(60000)) / 60000, 1, tolerance = 0.1)
})

test_that("cond_convergence() gives shares by variable and the worst elements", {
  set.seed(2)
  good <- matrix(stats::rnorm(4000 * 3), 4000, dimnames = list(NULL, c("b[1]", "b[2]", "s")))
  bad <- good
  bad[, "b[2]"] <- bad[, "b[2]"] + rep(c(0, 0, 0, 2), each = 1000)
  chain <- rep(1:4, each = 1000)
  r <- cond_convergence(fake_fit(good, chain))
  expect_true(attr(r, "passed"))
  r <- cond_convergence(fake_fit(cbind(bad, fixed = 1), chain))
  expect_equal(r$check, c("b", "s"))
  expect_equal(r$rhat_ok, c(0.5, 1))
  expect_equal(r$passed, c(FALSE, TRUE))
  expect_equal(attr(r, "worst")$par[1], "b[2]")
  expect_output(print(r), "Failed: b")
  expect_error(cond_convergence(list()), "needs draws from cond_gibbs")
})

test_that("summary() picks variables and diagnostics", {
  set.seed(3)
  f <- cond_gibbs(cond_model(model_2pl, sim_2pl(N = 30, J = 4)), n_iter = 100, n_burn = 50, chains = 2)
  expect_equal(summary(f, pars = c("a", "b[2]"))$par, c(paste0("a[", 1:4, "]"), "b[2]"))
  expect_true(all(c("ess_bulk", "ess_tail", "rhat") %in% names(summary(f, pars = "a", diagnostics = "rank"))))
  expect_error(summary(f, pars = "bb"), "`bb` in `pars` is not in the draws")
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
    x <- posterior::as_draws(f)
    expect_equal(posterior::nchains(x), 3)
    expect_equal(posterior::niterations(x), 30)
    expect_equal(posterior::summarise_draws(x, "mean")$mean, unname(colMeans(f$draws)))
  }
})
