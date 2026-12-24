# 題目外洩的檢定（Sinharay, 2020）

fit_at <- function(w, d = birt_data(w)) {
  fit <- suppressWarnings(cond_ecm(cond_model(birt_model(w), d), max_iter = 1))
  v <- birt_ref("ecm")[[paste0(w, "_2pl_free")]]$values
  fit$values[names(v)] <- v
  fit
}

test_that("the statistics are those of birtRcpp at the same parameter values", {
  for (w in c("null", "latent")) {
    r <- birt_ref("tests")$preknowledge[[w]]
    x <- cond_preknowledge(fit_at(w), compromised = 1:2)
    v <- setdiff(names(r), "id")
    expect_true(all(v %in% names(x)))
    gap <- abs(as.matrix(as.data.frame(x)[v]) - as.matrix(r[v]))
    # 全對或全錯的人兩個能力都在端點，L_s 是 0；birtRcpp 的 optimize() 停在端點附近，留下約 1e-3 的誤差
    score <- tapply(birt_data(w)$y, birt_data(w)$person, mean)
    extreme <- score %in% c(0, 1)
    expect_equal(x$L_s[extreme], rep(0, sum(extreme)))
    expect_lt(max(gap[!extreme, ]), 1e-5, label = w)
    expect_lt(max(gap[extreme, ]), 2e-3, label = w)
    expect_equal(x$df, rep(5, 200))
  }
})

test_that("item labels, logical sets and posterior means give the same", {
  d <- birt_data("null")
  fit <- fit_at("null")
  x <- cond_preknowledge(fit, 1:2)
  expect_equal(cond_preknowledge(fit, rep(c(TRUE, FALSE), c(2, 4))), x)
  d$item <- factor(sprintf("i%d", d$item))
  expect_equal(cond_preknowledge(fit_at("null", d), c("i1", "i2")), x)
  v <- birt_ref("ecm")$null_2pl_free$values
  up <- lapply(v, \(x) x * 1.1)
  down <- lapply(v, \(x) x * 0.9)
  expect_equal(cond_preknowledge(draws_of_values(fit$cm, up, down), 1:2), x, tolerance = 1e-8)
  expect_error(cond_preknowledge(fit_at("null", d), c("i1", "i9")), "names `i9`")
  expect_error(cond_preknowledge(fit, 1:6), "not all")
  expect_error(cond_preknowledge(fit, 0:2), "from 1 to 6")
})

test_that("missing cells are left out, person by person", {
  d <- birt_data("null")
  gone <- which(d$person == 3 & d$item %in% 1:2 | d$person == 5 & d$item == 4)
  d$y[gone] <- NA
  d$lt[gone] <- NA
  fit <- suppressMessages(fit_at("null", d))
  x <- cond_preknowledge(fit, 1:2)
  full <- cond_preknowledge(fit_at("null"), 1:2)
  expect_equal(x[-c(3, 5), ], full[-c(3, 5), ], ignore_attr = TRUE, tolerance = 1e-8)
  expect_true(is.na(x$L_s[3]) && is.na(x$Lambda_s[3]) && is.finite(x$chi_pf[3]))
  v <- fit$values
  r <- which(d$person == 5 & d$item != 4)
  w <- 1 / v$s2[d$item[r]]
  tau <- v$lam[d$item[r]] - d$lt[r]
  expect_equal(x$chi_pf[5], sum(w * (tau - sum(w * tau) / sum(w))^2), tolerance = 1e-10)
  expect_equal(x$df[5], 4)
})

test_that("it needs one speed per person", {
  expect_error(cond_preknowledge(fit_at("cross"), 1:2), "`theta` moves the mean of `lt` by a different amount")
  expect_error(cond_preknowledge(fit_at("null"), 1:2, time = "y"), "normal or lognormal")
  expect_error(cond_preknowledge(fit_at("irt"), 1:2), "observed variables are `y`; set `time`")
})
