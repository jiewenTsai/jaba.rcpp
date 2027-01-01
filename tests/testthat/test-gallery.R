# inst/examples: every program must run. The two that are compared with published numbers use real data from LNIRT

run_example <- function(name, n_iter, n_burn, n_person = NULL) {
  old <- options(rt.n_iter = n_iter, rt.n_burn = n_burn, rt.n_person = n_person)
  on.exit(options(old))
  env <- new.env(parent = globalenv())
  utils::capture.output(suppressMessages(sys.source(system.file("examples", paste0(name, ".R"), package = "jaba.rcpp"), env)))
  env
}

test_that("the examples with simulated data run", {
  for (name in c("rt_testlet", "rt_conditional_dependence", "rt_mirt")) {
    env <- run_example(name, 60, 20, 100)
    expect_true(all(is.finite(as.matrix(if (name == "rt_testlet") env$two_pl else env$f))), info = name)
  }
})

test_that("the five response time models are complete: each one can be fitted", {
  skip_on_cran()
  env <- run_example("rt_models", 100, 50)
  expect_true(env$f_null$converged && env$f_cross$converged)
  # The times are generated from null; the correlation of ability and speed is about 0.55
  expect_lt(abs(median(env$r) - 0.55), 0.15)
  for (name in c("irt", "latreg", "latent")) {
    g <- jaba.graph::jaba_graph(env[[name]], env$d)
    g <- if (name == "irt") jaba.graph::integrate_out(g, theta) else jaba.graph::integrate_out(g, theta, zeta)
    expect_true(suppressMessages(jaba.graph::fit(g, ecm()))$converged, info = name)
  }
})

test_that("the example of DIF finds the item", {
  skip_if_not_installed("strucchange")
  env <- run_example("score_test", NULL, NULL)
  expect_equal(which(p.adjust(env$p, "holm") < 0.05), c("b[2]" = 2L))
})

test_that("the model of LNIRT gives the numbers of Fox & Marianti (2017)", {
  skip_on_cran()
  skip_if_not_installed("LNIRT")
  env <- run_example("rt_lnirt", 400, 150)
  z <- (colMeans(env$draws) - env$published) / apply(env$draws, 2, sd)
  expect_lt(max(abs(z)), 2)
  # The paper: 124 persons
  expect_lte(abs(sum(env$flagged) - 124), 3)
})

test_that("variable speed is close to the numbers of LNIRTQ", {
  skip_on_cran()
  skip_if_not_installed("LNIRT")
  env <- run_example("rt_variable_speed", 4000, 1000)
  z <- (colMeans(env$draws) - env$published) / apply(env$draws, 2, sd)
  expect_lt(max(abs(z)), 2.5)
  expect_lt(abs(mean(env$draws[, "cor0"]) - 0.716), 0.08)
})
