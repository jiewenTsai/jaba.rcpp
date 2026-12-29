# CML 的檢查要真的比較兩個算式：正確時只剩捨入誤差，算錯時看得出來

test_that("cond_check_conditionals() compares the conditional likelihood with the full model", {
  rasch <- jaba.graph::jaba_model({
    b ~ normal(0, 1.5, dim = J) |> fix(c(0, NA, NA, NA, NA))
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  d <- sim_2pl(N = 60, J = 5, seed = 5)
  d$log_t <- NULL
  # 缺漏的題目
  keep <- c(TRUE, rep(c(TRUE, TRUE, FALSE), length.out = length(d$y) - 1))
  for (w in c("y", "person", "item")) d[[w]] <- d[[w]][keep]
  cm <- cond_model(rasch, d, cml = "theta")
  set.seed(1)
  expect_lt(max(cond_check_conditionals(cm)), 1e-8)
  # 充分統計量少算一個人：以前也回報 0
  bad <- cm
  bad$cml$m[2, 1] <- bad$cml$m[2, 1] - 1
  expect_gt(max(cond_check_conditionals(bad)), 0.01)

  pcm <- jaba.graph::jaba_model({
    d ~ normal(0, 2, dim = c(J, L)) |> fix(fx)
    theta ~ normal(0, 1, dim = N)
    y ~ partial_credit(eta = theta[person], steps = d[item, ], observed = TRUE)
  })
  p <- sim_poly(N = 60, J = 4, K = 3, type = "pcm")
  fx <- matrix(NA_real_, 4, 2)
  fx[1, 1] <- 0
  cm <- cond_model(pcm, c(p[c("y", "person", "item")], list(N = 60, J = 4, L = 2, fx = fx)), cml = "theta")
  set.seed(1)
  expect_lt(max(cond_check_conditionals(cm)), 1e-8)
  cm$cml$counts[[1]][3] <- cm$cml$counts[[1]][3] + 1
  expect_gt(max(cond_check_conditionals(cm)), 0.01)
})
