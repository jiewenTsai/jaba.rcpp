# ECM 之後的標準誤（觀察資訊）

model_2pl_si <- jaba.ir::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  d ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
})

test_that("2PL standard errors match mirt's observed information (Oakes)", {
  skip_if_not_installed("mirt")
  d <- sim_2pl(N = 500, J = 6, seed = 3)
  fit <- cond_ecm(cond_model(model_2pl_si, d), prior = "ml", tol = 1e-11, n_nodes = 61)
  se <- cond_se(fit)
  Y <- matrix(d$y, d$N, d$J)
  mm <- mirt::mirt(as.data.frame(Y), 1, itemtype = "2PL", SE = TRUE, SE.type = "Oakes", verbose = FALSE,
    quadpts = 61, TOL = 1e-10)
  co <- mirt::coef(mm, printSE = TRUE)
  a_se <- sapply(1:d$J, \(j) co[[j]]["SE", "a1"])
  d_se <- sapply(1:d$J, \(j) co[[j]]["SE", "d"])
  a_est <- sapply(1:d$J, \(j) co[[j]]["par", "a1"])
  expect_close(fit$values$a, a_est, 1e-4)
  expect_lt(max(abs(se$se$a / a_se - 1)), 2e-3)
  expect_lt(max(abs(se$se$d / d_se - 1)), 2e-3)
  # 外積近似：同一個量級
  x <- cond_se(fit, method = "xpd")
  expect_lt(max(abs(x$se$a / se$se$a - 1)), 0.3)
  expect_equal(x$n_eval, 2 * 12 + 1)
})

test_that("fixed elements get NA and MAP uses the log posterior", {
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 0.5, dim = J, lower = 0) |> fix(fa)
    d ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
  })
  dd <- sim_2pl(N = 200, J = 4, seed = 4)
  dd$fa <- c(1, NA, NA, NA)
  ml <- cond_ecm(cond_model(m, dd), prior = "ml", tol = 1e-10)
  map <- cond_ecm(cond_model(m, dd), prior = "map", tol = 1e-10)
  s_ml <- cond_se(ml)
  s_map <- cond_se(map)
  expect_true(is.na(s_ml$se$a[1]))
  expect_true(all(is.finite(s_ml$se$a[-1])))
  # 引擎 B：optimHess（梯度差分）在同一個目標函數上的共變數
  setup <- map$setup
  blocks <- map$plan[setup$params]
  u <- jaba:::ecm_pack(blocks, map$values)
  free <- is.finite(u) & unlist(lapply(blocks, \(b) if (is.null(b$free)) rep(TRUE, jaba:::block_n_free(b)) else b$free))
  f <- function(v) {
    w <- u
    w[free] <- v
    jaba:::ecm_objective(map$cm, setup, jaba:::ecm_unpack(blocks, w, map$values))$value
  }
  H <- stats::optimHess(u[free], f)
  expect_lt(max(abs(solve(-H) - s_map$vcov_free) / sqrt(outer(diag(solve(-H)), diag(solve(-H))))), 1e-3)
  expect_error(cond_se(map, method = "xpd"), "prior = \"ml\"")
})

test_that("CFA standard errors match lavaan's observed information", {
  skip_if_not_installed("lavaan")
  d <- sim_cfa(N = 300)
  d$mk <- c(1, 0, 0, 1, 0, 0)
  fit <- cond_ecm(cond_model(model_cfa_q, d), prior = "ml", tol = 1e-10, n_nodes = 5)
  se <- cond_se(fit)
  Y <- as.data.frame(matrix(d$y, d$N, d$J))
  names(Y) <- paste0("y", 1:6)
  lv <- lavaan::cfa("f1 =~ y1 + y2 + y3\nf2 =~ y4 + y5 + y6", Y, meanstructure = TRUE,
    information = "observed", likelihood = "normal")
  pe <- lavaan::parameterEstimates(lv)
  lam <- pe[pe$op == "=~" & pe$se > 0, ]
  expect_close(fit$values$lam[c(2, 3, 5, 6)], lam$est, 2e-3)
  expect_lt(max(abs(se$se$lam[c(2, 3, 5, 6)] / lam$se - 1)), 0.02)
  res <- pe[pe$op == "~~" & pe$lhs == pe$rhs & grepl("^y", pe$lhs), ]
  expect_lt(max(abs(se$se$psi / res$se - 1)), 0.02)
  nu <- pe[pe$op == "~1" & grepl("^y", pe$lhs), ]
  expect_lt(max(abs(se$se$nu / nu$se - 1)), 0.02)
  # 共變數矩陣：對角元素與共變數
  ph <- pe[pe$op == "~~" & pe$lhs %in% c("f1", "f2"), ]
  phi_se <- c(ph$se[ph$lhs == "f1" & ph$rhs == "f1"], ph$se[ph$lhs == "f1" & ph$rhs == "f2"],
    ph$se[ph$lhs == "f2" & ph$rhs == "f2"])
  expect_lt(max(abs(se$se$Phi[c(1, 2, 4)] / phi_se - 1)), 0.02)
})

test_that("auto takes Louis, and the other ways to the Hessian agree", {
  d <- sim_2pl(N = 150, J = 4, seed = 6)
  for (prior in c("ml", "map")) {
    fit <- cond_ecm(cond_model(model_2pl, d), prior = prior, tol = 1e-10)
    s <- cond_se(fit)
    expect_equal(s$method, "louis")
    expect_equal(cond_se(fit, "louis")$se_vector, s$se_vector)
    # 直接差分的步長約 0.02 個標準誤，截斷誤差在千分之一上下
    expect_equal(cond_se(fit, "hessian")$se_vector, s$se_vector, tolerance = 2e-3)
    # map 的 sandwich：H 含先驗，分數對平均算
    fr <- fit_frame(fit, collapse = FALSE)
    S <- unit_scores(fr$unit_loglik, fr$v0)
    V <- s$vcov_free %*% (crossprod(S) - nrow(S) * tcrossprod(colMeans(S))) %*% s$vcov_free
    expect_equal(cond_se(fit, "sandwich")$vcov_free, V, tolerance = 1e-5, ignore_attr = TRUE)
  }
})

test_that("models outside Louis' identity use the differences of the gradient", {
  d <- c(sim_cfa(N = 120), list(mk = rep(c(1, 0, 0), 2)))
  fit <- suppressWarnings(cond_ecm(cond_model(model_cfa_q, d), prior = "ml", n_nodes = 5))
  a <- cond_se(fit)
  expect_equal(a$method, "gradient")
  expect_equal(a$se_vector, cond_se(fit, "hessian")$se_vector, tolerance = 1e-3)
  expect_error(cond_se(fit, "louis"), "Use method = \"auto\"")
})

test_that("the prior of a lasso does not count as data with kinks", {
  m <- jaba.ir::jaba_model({
    d ~ double_exponential(0, 0.05, dim = 3)
    s ~ half_normal(5)
    y ~ normal(d[g], s, observed = TRUE)
  })
  set.seed(1)
  g <- rep(1:3, each = 30)
  y <- rnorm(90, c(0, 0, 3)[g])
  fit <- cond_ecm(cond_model(m, list(y = y, g = g)), tol = 1e-12)
  expect_no_warning(s <- cond_se(fit))
  zero <- fit$values$d == 0
  expect_true(any(zero) && !all(zero))
  expect_true(all(is.na(s$se$d[zero])))
  # 直接寫的目標函數：設成 0 的元素固定，其他元素與 s 的 Hessian
  f <- \(v) {
    d <- replace(fit$values$d, which(!zero), v[-1])
    sum(dnorm(y, d[g], v[1], log = TRUE)) + dnorm(v[1], 0, 5, log = TRUE) - sum(abs(d)) / 0.05
  }
  H <- stats::optimHess(c(fit$values$s, fit$values$d[!zero]), f)
  expect_equal(unname(c(s$se$s, s$se$d[!zero])), sqrt(diag(solve(-H))), tolerance = 1e-3)
  # map 的檢查也不把它當成分位數模型
  expect_no_warning(cond_check_ecm(fit, n_start = 0))
})
