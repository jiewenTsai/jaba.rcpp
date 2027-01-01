# Slow: about 10 to 30 seconds per model. Runs only with JABA_COND_LONG=true
test_that("Geweke: PG, probit, gamma and MH-within-Gibbs samplers reproduce the prior", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  set.seed(6)
  for (m in list(model_2pl, model_probit_ln, model_rt, model_prec)) {
    cm <- cond_model(m, sim_2pl(N = 4, J = 3))
    res <- cond_geweke(cm, n_iter = 20000, n_forward = 20000)
    expect_lt(max(abs(res$z)), z_max)
  }
})

test_that("Geweke: the Polya-Gamma and probit samplers reproduce the prior", {
  skip_on_cran()
  set.seed(8)
  for (m in list(model_2pl, model_probit_ln)) {
    res <- cond_geweke(cond_model(m, sim_2pl(N = 4, J = 3)), n_iter = 20000, n_forward = 20000)
    expect_lt(max(abs(res$z)), z_max)
  }
})
