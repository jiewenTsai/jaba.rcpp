# How tables and checks are printed

test_that("a table prints 3 decimals and keeps the values", {
  x <- as_cond_table(data.frame(par = c("a", "bb"), estimate = c(1.23456, -0.1), n = c(3L, 12L), p.value = c(0.0004, 0.25)),
    title = "Title", note = "Note")
  expect_equal(utils::capture.output(print(x)), c(
    "Title",
    "par  estimate   n  p.value",
    "a       1.235   3   <0.001",
    "bb     -0.100  12    0.250",
    "Note"))
  expect_identical(x$estimate, c(1.23456, -0.1))
  expect_output(print(x, digits = 1), "1.2")
  expect_identical(as.data.frame(x)$n, c(3L, 12L))
})

test_that("a long table prints 40 rows, missing values are blank", {
  x <- as_cond_table(data.frame(par = sprintf("b[%d]", 1:45), estimate = c(NA, 2:45)))
  out <- utils::capture.output(print(x))
  expect_length(out, 42)
  expect_equal(out[2], "b[1]")
  expect_equal(out[42], "... 5 more rows, print(x, n = Inf) shows them")
  expect_length(utils::capture.output(print(x, n = Inf)), 46)
  # Prints in the same way after taking some of the rows
  expect_length(utils::capture.output(print(x[2:3, ])), 3)
  # Only one column, no rows
  expect_equal(utils::capture.output(print(as_cond_table(data.frame(z = numeric())))), "z")
})

test_that("a check says whether everything passed", {
  x <- as_cond_check(data.frame(check = c("gradient", "gain"), worst = c(2e-9, 0.5), limit = c(1e-8, 1e-6), passed = c(TRUE, FALSE)),
    title = "Checks")
  expect_s3_class(x, "jaba_cond_table")
  expect_false(attr(x, "passed"))
  expect_equal(utils::capture.output(print(x)), c(
    "Checks",
    "check     worst  limit  passed",
    "gradient  2e-09  1e-08  TRUE",
    "gain        0.5  1e-06  FALSE",
    "Failed: gain"))
  ok <- as_cond_check(data.frame(check = "gradient", worst = 0, passed = NA))
  expect_true(attr(ok, "passed"))
  expect_output(print(ok), "All checks passed")
  # Without a passed column, give the result yourself
  z <- as_cond_check(data.frame(z = 5), passed = FALSE)
  expect_equal(utils::tail(utils::capture.output(print(z)), 1), "Failed")
})

test_that("closest_name() finds a typing error and nothing else", {
  expect_equal(closest_name("tehta", c("beta", "theta")), "theta")
  expect_equal(closest_name("sigma2T", c("sigma2t", "sigma")), "sigma2t")
  expect_null(closest_name("speed", c("a", "b", "theta")))
  expect_null(closest_name("x", character()))
  expect_equal(did_you_mean("lamda", c("lambda", "rho")), " Did you mean `lambda`?")
  expect_equal(did_you_mean("zzz", c("lambda", "rho")), "")
})
