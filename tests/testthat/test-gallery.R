# inst/examples/rt_*.R：每個程式都要能跑。和論文的數字比較的三個用 LNIRT 的真實資料

run_example <- function(name, n_iter, n_burn, n_person = NULL) {
  old <- options(rt.n_iter = n_iter, rt.n_burn = n_burn, rt.n_person = n_person)
  on.exit(options(old))
  env <- new.env(parent = globalenv())
  utils::capture.output(suppressMessages(sys.source(system.file("examples", paste0(name, ".R"), package = "jaba.rcpp"), env)))
  env
}

# rt_testlet 等三個用模擬資料
test_that("the simulated examples run", {
  for (name in c("rt_testlet", "rt_conditional_dependence", "rt_mirt")) {
    env <- run_example(name, 60, 20, 100)
    expect_type(attr(env$d, "truth"), "list")
  }
})

test_that("the model of LNIRT gives the numbers of Fox & Marianti (2017)", {
  skip_on_cran()
  skip_if_not_installed("LNIRT")
  env <- run_example("rt_lnirt", 400, 150)
  z <- (colMeans(env$draws) - env$published) / apply(env$draws, 2, sd)
  expect_lt(max(abs(z)), 2)
  # 論文：124 人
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

test_that("item preknowledge gives the shares of Sinharay (2020), and those of birtRcpp for L_s", {
  skip_on_cran()
  skip_if_not_installed("LNIRT")
  env <- run_example("rt_preknowledge", 400, 150)
  expect_equal(c(env$d$N, sum(env$flagged)), c(1624, 41))
  got <- unname(env$significant)
  expect_lte(max(abs(got[1, ] - c(10, 15, 27, 29))), 1)
  expect_lte(max(abs(got[2, ] - c(1, 3, 22, 29))), 1)
  # 論文是 0 3 10 19；birtRcpp 在同一份資料是 0 1 7 17。一個人是 2.4%
  expect_lte(max(abs(got[3, ] - c(0, 1, 7, 17))), 3)
})
