# 信度與每人的事後平均

test_that("reliability and person estimates are those of birtRcpp", {
  for (w in c("irt", "null")) {
    r <- birt_ref("ecm")[[paste0(w, "_2pl_free")]]
    fit <- cond_ecm(cond_model(birt_model(w), birt_data(w)), prior = "ml", tol = 1e-8)
    s <- cond_scores(fit)
    if (w == "irt") {
      expect_named(s, c("unit", "theta", "se"))
      expect_lt(max(abs(cbind(s$theta, s$se) - cbind(r$eap[, "theta"], r$psd[, "theta"]))), 1e-3)
      expect_named(cond_reliability(fit), "theta")
    } else {
      expect_named(s, c("unit", "theta", "theta_se", "zeta", "zeta_se"))
      expect_lt(max(abs(as.matrix(s[c("theta", "zeta")]) - r$eap)), 1e-3)
      expect_lt(max(abs(as.matrix(s[c("theta_se", "zeta_se")]) - r$psd)), 1e-3)
      expect_lt(max(abs(cond_reliability(fit) - c(0.5759577, 0.8438040))), 1e-5)
      expect_equal(cond_reliability(fit, "zeta"), cond_reliability(fit)["zeta"])
    }
    expect_lt(max(abs(cond_reliability(fit) - unlist(r$reliability))), 1e-5)
  }
})

test_that("draws give the posterior mean and sd of the persons", {
  d <- birt_small("null")
  cm <- cond_model(birt_model("null"), d)
  set.seed(7)
  fit <- cond_gibbs(cm, n_iter = 60, n_burn = 40)
  s <- cond_scores(fit)
  D <- fit$draws[, sprintf("zeta[%d]", 1:8)]
  expect_equal(s$zeta, unname(colMeans(D)))
  expect_equal(s$zeta_se, unname(apply(D, 2, sd)))
  expect_equal(cond_reliability(fit)[["zeta"]], var(colMeans(D)) / (var(colMeans(D)) + mean(apply(D, 2, var))))
  expect_named(cond_scores(fit, vars = "zeta"), c("unit", "theta", "se"))
  expect_error(cond_scores(fit, "wle"), "cond_ecm")
  expect_error(cond_scores(fit, vars = "zetta"), "Did you mean `zeta`")
  short <- cond_gibbs(cm, n_iter = 5, n_burn = 5, monitor = "a")
  expect_error(cond_scores(short), "`theta`.*monitor")
  expect_error(cond_reliability(cond_ecm(cm, max_iter = 2), "lam"), "They are `theta`, `zeta`") |> suppressWarnings()
})

test_that("collapsed draws, matrices of latent values and labels", {
  d <- sim_2pl(N = 30, J = 4)
  d$person <- factor(sprintf("s%02d", d$person))
  cm <- cond_model(model_2pl, d)
  set.seed(8)
  g <- cond_gibbs(cm, n_iter = 50, n_burn = 50, collapse = TRUE)
  s <- cond_scores(g)
  expect_equal(s$theta, g$eap)
  expect_equal(s$unit[1:2], c("s01", "s02"))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    eta ~ multi_normal(m0, S0, dim = N) |> quadrature()
    y ~ bernoulli(logit = eta[person, dm[item]] - b[item], observed = TRUE)
  })
  d <- sim_2pl(N = 30, J = 4)
  d <- c(d, list(m0 = c(0, 0), S0 = diag(2) * 0.5 + 0.5, dm = c(1, 1, 2, 2)))
  fit <- cond_ecm(cond_model(m, d))
  s <- cond_scores(fit)
  expect_named(s, c("unit", "eta_1", "eta_1_se", "eta_2", "eta_2_se"))
  expect_equal(cbind(s$eta_1, s$eta_2), fit$eap)
  g <- cond_gibbs(cond_model(m, d), n_iter = 20, n_burn = 10)
  expect_equal(cond_scores(g)$eta_2, unname(colMeans(g$draws[, sprintf("eta[%d]", 31:60)])))
})
