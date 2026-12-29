# 幾條鏈、起始值、稀釋、逐次平均與接著跑（R/chains.R）

cm_small <- function(seed = 1) cond_model(model_2pl, sim_2pl(N = 40, J = 4, seed = seed))

test_that("thin keeps every k-th sweep, and keep_mean uses all of them", {
  cm <- cm_small()
  run <- function(...) {
    set.seed(1)
    cond_gibbs(cm, n_iter = 60, n_burn = 20, ...)
  }
  a <- run()
  b <- run(thin = 5, keep_mean = c("theta", "b"))
  expect_identical(b$draws, a$draws[seq(5, 60, 5), ])
  col <- paste0("theta[", 1:40, "]")
  expect_equal(b$mean$theta$mean, unname(colMeans(a$draws[, col])))
  expect_equal(b$mean$theta$sd, unname(apply(a$draws[, col], 2, stats::sd)))
  expect_equal(row.names(b$mean$b), paste0("b[", 1:4, "]"))
  # 幾條鏈合起來
  two <- run(chains = 2, keep_mean = "theta")
  expect_equal(two$mean$theta$mean, unname(colMeans(two$draws[, col])))
  expect_equal(two$mean$theta$sd, unname(apply(two$draws[, col], 2, stats::sd)))
})

test_that("cond_fit() gives the draws of cond_gibbs(), with chains and all settings", {
  cm <- cm_small()
  set.seed(1)
  a <- cond_gibbs(cm, n_iter = 40, n_burn = 20, chains = 2, thin = 2, keep_mean = "theta")
  set.seed(1)
  b <- cond_fit(cond_setup(cm, "gibbs", chains = 2, thin = 2, keep_mean = "theta"), n_iter = 40, n_burn = 20)
  expect_identical(a$draws, b$draws)
  expect_identical(a$mean, b$mean)
  # 自己的步驟也有好幾條鏈
  s <- set_step(cond_setup(cm, "gibbs", chains = 2), "b", cond_step_mala("b"))
  f <- cond_fit(s, n_iter = 40, n_burn = 20)
  expect_equal(f$n_chains, 2L)
  expect_equal(as.vector(table(f$chain)), c(40, 40))
})

test_that("cond_continue() goes on where the chains stopped", {
  cm <- cm_small()
  s <- set_step(cond_setup(cm, "gibbs", thin = 3, keep_mean = "theta"), "b", cond_step_mala("b"))
  set.seed(1)
  whole <- cond_fit(s, n_iter = 100, n_burn = 250)
  set.seed(1)
  first <- cond_fit(s, n_iter = 40, n_burn = 250)
  both <- cond_continue(first, 60)
  expect_identical(both$draws, whole$draws)
  expect_equal(both$mean, whole$mean)
  expect_equal(both$accept, whole$accept)
  set.seed(2)
  two <- cond_continue(cond_gibbs(cm, n_iter = 30, n_burn = 20, chains = 2), 20)
  expect_equal(as.vector(table(two$chain)), c(50, 50))
  expect_error(cond_continue(cond_ecm(cm), 10), "must come from cond_gibbs()")
  col <- cond_gibbs(cm, n_iter = 40, n_burn = 40, collapse = TRUE, n_weights = 0)
  expect_error(cond_continue(col, 10), "cannot be continued")
})

test_that("chains start apart by default, and from a fit or a list on request", {
  cm <- cm_small()
  starts <- \(init, chains) { f <- jaba.rcpp:::chain_inits(cm, init, chains); lapply(seq_len(chains), f) }
  set.seed(1)
  s <- starts(NULL, 3)
  expect_false(identical(s[[1]]$b, s[[2]]$b))
  expect_true(all(vapply(s, \(v) all(v$a > 0) && is.finite(jaba.rcpp:::full_logjoint(cm, v)), logical(1))))
  expect_null(starts(NULL, 1)[[1]])
  e <- cond_ecm(cm)
  one <- starts(e, 1)[[1]]
  expect_equal(as.vector(one$b), as.vector(e$values$b))
  expect_equal(as.vector(one$theta), e$eap)
  many <- starts(e, 200)
  se <- cond_se(e)$se
  spread <- apply(vapply(many, \(v) as.vector(v$b), numeric(4)), 1, stats::sd)
  expect_true(all(spread / se$b > 0.8 & spread / se$b < 1.25))
  g <- cond_gibbs(cm, n_iter = 20, n_burn = 10, chains = 2)
  expect_identical(starts(g, 2)[[2]]$theta, g$resume$chains[[2]]$state$values$theta)
  f <- cond_gibbs(cm, init = e, n_iter = 20, n_burn = 10, chains = 2)
  expect_equal(nrow(f$draws), 40)
  expect_equal(nrow(cond_gibbs(cm, init = list(b = rep(0, 4)), n_iter = 20, n_burn = 10)$draws), 20)
})

test_that("a fit of other data or another model is refused as a start", {
  cm <- cm_small()
  e <- cond_ecm(cm)
  expect_error(cond_gibbs(cm_small(seed = 2), init = e, n_iter = 10, n_burn = 5), "its data are different (`y`)", fixed = TRUE)
  other <- cond_model(jaba.graph::jaba_model({
    a ~ normal(1, 0.4, dim = J, lower = 0)
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  }), sim_2pl(N = 40, J = 4))
  expect_error(cond_gibbs(other, init = e, n_iter = 10, n_burn = 5), "it is from another model")
})

test_that("settings that cannot work stop with a message", {
  cm <- cm_small()
  expect_error(cond_gibbs(cm, n_iter = 1, n_burn = 5), "keeps 1 draw of each chain; at least 2 are needed")
  expect_error(cond_gibbs(cm, n_iter = 10, n_burn = 5, thin = 6), "n_iter = 10 with thin = 6 keeps 1 draw")
  expect_error(cond_fit(cond_setup(cm, "gibbs"), n_iter = 1), "at least 2 are needed")
  expect_error(cond_gibbs(cm, monitor = "thetta"), "`thetta` in `monitor` is not an estimated variable. Did you mean `theta`?", fixed = TRUE)
  expect_error(cond_gibbs(cm, chains = 0), "`chains` must be")
  expect_error(cond_gibbs(cm, init = "fit"), "must be \"random\"", fixed = TRUE)
  expect_error(cond_gibbs(cm, init = list(list(b = 1:4), list(b = 1:4)), chains = 3), "holds 2 sets of starting values")
  expect_error(cond_gibbs(cm, collapse = TRUE, keep_mean = "theta"), "not available with collapse = TRUE")
})

test_that("the progress line names the chain and the time left", {
  expect_equal(jaba.rcpp:::progress_line(c(2, 4), 300, 3000, 1000, 27), "chain 2 of 4:  10% (burn-in), 27 s left")
  expect_equal(jaba.rcpp:::progress_line(c(1, 1), 1500, 3000, 1000, 600), "chain 1 of 1:  50%, 10 min left")
})
