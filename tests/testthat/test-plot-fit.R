# The two kinds of figures of plot(): they run without error, choosing parameters, messages

test_that("coef and trace for ECM and Gibbs", {
  cm <- cond_model(birt_model("cross"), birt_data("cross"))
  fit <- cond_ecm(cm)
  g <- cond_gibbs(cm, n_iter = 60, n_burn = 10, chains = 2)
  pdf(NULL)
  on.exit(dev.off())
  before <- par("mfrow")
  expect_silent(expect_identical(plot(fit), fit))
  expect_silent(plot(fit, "trace"))
  expect_silent(plot(fit, pars = c("rho", "v")))
  expect_silent(plot(fit, pars = "a[2]"))
  expect_silent(plot(g))
  expect_silent(plot(g, "trace", pars = "v"))
  expect_message(plot(g, "trace"), "first 9 of 31")
  expect_equal(par("mfrow"), before)
  expect_error(plot(fit, pars = "rhoo"), "no parameter is called `rhoo`. Did you mean `rho`")
  expect_error(plot(fit, "trace", pars = "a"), "`pars` is for type")
})

test_that("summary(), confint() and plot() pick elements with one function, in the order that was asked", {
  n <- c("a[1]", "a[2]", "b[1]", "v")
  expect_equal(chosen_elements(NULL, n), 1:4)
  expect_equal(chosen_elements(c("v", "a"), n), c(4, 1, 2))
  expect_equal(chosen_elements("b[1]", n), 3)
  expect_equal(chosen_elements(c("a[2]", "a"), n), c(2, 1))
  expect_error(chosen_elements("vv", n), "no parameter is called `vv`. Did you mean `v`? The variables are a, b, v", fixed = TRUE)
})
