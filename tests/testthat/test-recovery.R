# cond_recovery() 與 cond_simstudy()

test_that("the numbers are those of birtRcpp", {
  ref <- birt_ref("tests")$recovery
  sims <- birt_ref("data")
  name <- c(a = "a", b = "b", lambda = "lam", sigma2t = "s2", ability = "theta")
  for (w in c("irt", "cross")) {
    fit <- cond_ecm(cond_model(birt_model(w), birt_data(w)), prior = "ml")
    true <- sims[[w]]$true
    truth <- list(a = true$a, b = true$b, lam = true$lambda, s2 = true$sigma2t, theta = true$theta)
    r <- cond_recovery(fit, truth[lengths(truth) > 0], coverage = FALSE)
    want <- ref[[w]]
    r <- r[match(name[want$par], r$par), ]
    expect_equal(r$n, want$n)
    expect_equal(r$bias, want$bias, tolerance = 1e-4)
    expect_equal(r$rmse, want$rmse, tolerance = 1e-4)
    expect_equal(r$corr, want$corr, tolerance = 1e-4)
  }
})

test_that("ECM and Gibbs: by hand, with coverage, elements in any order", {
  set.seed(1)
  m <- rt_model("irt")
  d <- cond_simulate(m, rt_design(150, 5), at = list(a = 1.2, b = c(-1, -0.5, 0, 0.5, 1)))
  cm <- cond_model(m, d)
  fit <- cond_ecm(cm)
  r <- cond_recovery(fit, d)
  expect_s3_class(r, "jaba_cond_table")
  truth <- attr(d, "truth")
  expect_equal(r$bias[r$par == "b"], mean(fit$values$b - truth$b))
  expect_equal(r$corr[r$par == "a"], NA_real_)
  ci <- confint(fit)[sprintf("b[item%02d]", 1:5), ]
  expect_equal(r$coverage[r$par == "b"], mean(ci[, 1] <= truth$b & truth$b <= ci[, 2]))
  inside <- abs(fit$eap - truth$theta) <= qnorm(0.975) * fit$psd
  expect_equal(r$coverage[r$par == "theta"], mean(inside))
  expect_equal(cond_recovery(fit, truth, pars = "b")$n, 5)
  g <- cond_gibbs(cm, n_iter = 300, n_burn = 100)
  s <- cond_recovery(g, d)
  b <- colMeans(g$draws[, sprintf("b[item%02d]", 1:5)])
  expect_equal(s$rmse[s$par == "b"], sqrt(mean((b - truth$b)^2)))
  g$draws <- g$draws[, rev(seq_len(ncol(g$draws)))]
  expect_equal(cond_recovery(g, d), s[match(cond_recovery(g, d)$par, s$par), ], ignore_attr = TRUE)
  expect_error(cond_recovery(fit, list(zz = 1)), "no variable in common")
  expect_error(cond_recovery(fit, truth, pars = "bb"), "`bb` is not in `truth`")
  expect_error(cond_recovery(fit, list(b = 1:3)), "5 estimates and 3 true values")
  expect_error(cond_recovery(fit, 1:3), "named list")
  expect_error(cond_recovery(list(), truth), "needs a fit")
})

test_that("cond_simstudy(): one row per replication and variable; failures are kept and named", {
  m <- rt_model("irt", "1pl")
  design <- rt_design(150, 4)
  at <- list(b = c(-1, 0, 0.5, 1))
  s <- cond_simstudy(m, design, at, n_rep = 3, seed = 5, pars = "b")
  expect_equal(s$rep, 1:3)
  expect_true(all(s$converged))
  expect_true(all(c("par", "bias", "rmse", "coverage", "error") %in% names(s)))
  expect_equal(cond_simstudy(m, design, at, n_rep = 3, seed = 5, pars = "b"), s)
  # 第一次重複就是用同一個種子手動做的
  set.seed(5)
  d <- cond_simulate(m, design, at = at)
  expect_equal(s$bias[1], cond_recovery(cond_ecm(cond_model(m, d)), d, pars = "b")$bias)
  k <- 0
  flaky <- function(cm) {
    k <<- k + 1
    if (k == 2) stop("out of luck")
    cond_ecm(cm)
  }
  expect_warning(f <- cond_simstudy(m, design, at, n_rep = 3, fit = flaky, seed = 5, pars = "b"), "1 of 3 replications stopped")
  expect_match(f$error[2], "out of luck")
  expect_equal(f$bias[3], s$bias[3])
  expect_error(cond_simstudy(m, design, at, n_rep = 2, fit = \(cm) stop("never")), "every replication.*never")
  # 擬合另一個模型
  two <- cond_simstudy(m, design, at, n_rep = 1, seed = 5, fit_model = rt_model("irt"), pars = "b", coverage = FALSE)
  expect_false(isTRUE(all.equal(two$bias, s$bias[1])))
})
