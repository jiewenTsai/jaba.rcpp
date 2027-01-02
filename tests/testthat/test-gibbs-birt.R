# The Gibbs posterior equals that of birtRcpp (fixtures/birt_gibbs.rds). About three minutes in all: runs only with
# JABA_COND_LONG=true

test_that("the posteriors of all model families are those of birtRcpp", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  runs <- list(irt = list("irt"), null = list("null"), latreg = list("latreg"), latent = list("latent"), cross = list("cross"),
    irt_1pl = list("irt", type = "1pl"), null_1pl = list("null", type = "1pl"), null_fixed = list("null", speed = "fixed"),
    cross_fixed = list("cross", speed = "fixed"), latent_0.25 = list("latent", quantile = 0.25), cross_0.25 = list("cross", quantile = 0.25))
  ref <- birt_ref("gibbs")$posterior
  for (n in names(runs)) {
    cm <- cond_model(do.call(birt_model, runs[[n]]), birt_data(runs[[n]][[1]]))
    set.seed(1)
    s <- summary(cond_gibbs(cm, n_iter = 8000, n_burn = 1000, monitor = setdiff(cm$est_vars, c("theta", "zeta"))))
    r <- ref[[n]]
    i <- match(r$par, s$par)
    ok <- !is.na(i) & r$ess > 0
    expect_gt(sum(ok), 6)
    s <- s[i[ok], ]
    r <- r[ok, ]
    z <- (s$estimate - r$mean) / sqrt(s$sd^2 / s$ess_bulk + r$sd^2 / r$ess)
    expect_lt(max(abs(z)), 4, label = sprintf("largest |z| of %s (%s)", n, s$par[which.max(abs(z))]))
    # Ratio of the standard deviations, only for elements with enough draws
    many <- s$ess_bulk > 400 & r$ess > 400
    ratio <- (s$sd / r$sd)[many]
    expect_true(all(ratio > 0.85 & ratio < 1.15), label = sprintf("sd ratios of %s between .85 and 1.15", n))
  }
})
