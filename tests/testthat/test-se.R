# Standard errors after ECM (observed information)

model_2pl_si <- jaba.graph::jaba_model({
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
  # Outer product approximation: the same order of magnitude
  x <- cond_se(fit, method = "xpd")
  expect_lt(max(abs(x$se$a / se$se$a - 1)), 0.3)
  expect_equal(x$n_eval, 2 * 12 + 1)
})

test_that("fixed elements get NA and MAP uses the log posterior", {
  m <- jaba.graph::jaba_model({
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
  # Engine B: covariance from optimHess (differences of the gradient) on the same objective
  setup <- map$setup
  blocks <- map$plan[setup$params]
  u <- jaba.rcpp:::ecm_pack(blocks, map$values)
  free <- is.finite(u) & unlist(lapply(blocks, \(b) if (is.null(b$free)) rep(TRUE, jaba.rcpp:::block_n_free(b)) else b$free))
  f <- function(v) {
    w <- u
    w[free] <- v
    jaba.rcpp:::ecm_objective(map$cm, setup, jaba.rcpp:::ecm_unpack(blocks, w, map$values))$value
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
  # Covariance matrix: diagonal elements and covariances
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
    # The step of direct differences is about 0.02 standard errors, so the truncation error is around one in a thousand
    expect_equal(cond_se(fit, "hessian")$se_vector, s$se_vector, tolerance = 2e-3)
    # sandwich for map: H includes the prior, the scores are taken around their mean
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
  m <- jaba.graph::jaba_model({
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
  # Objective written directly: the elements set to 0 are fixed; Hessian of the other elements and s
  f <- \(v) {
    d <- replace(fit$values$d, which(!zero), v[-1])
    sum(dnorm(y, d[g], v[1], log = TRUE)) + dnorm(v[1], 0, 5, log = TRUE) - sum(abs(d)) / 0.05
  }
  H <- stats::optimHess(c(fit$values$s, fit$values$d[!zero]), f)
  expect_equal(unname(c(s$se$s, s$se$d[!zero])), sqrt(diag(solve(-H))), tolerance = 1e-3)
  # The check of map does not take it for a quantile model either
  expect_no_warning(cond_check_ecm(fit, n_start = 0))
})

test_that("the number of units, and a grid that is too coarse for the standard errors", {
  # One row belongs to no person: nobs() is the same for both engines
  set.seed(1)
  d <- c(unclass(sim_2pl(N = 40)), list(q = rbinom(15, 1, 0.6)))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    p ~ beta(2, 2)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    q ~ bernoulli(p, observed = TRUE)
  })
  cm <- cond_model(m, d)
  fit <- cond_ecm(cm)
  expect_equal(nobs(fit), 55)
  expect_equal(nobs(cond_gibbs(cm, n_iter = 5, n_burn = 5)), 55)

  # Two correlated dimensions, ML solution with large slopes: the standard errors with 9 x 9 nodes are more than 30 percent
  # too small
  set.seed(2)
  N <- 200
  S <- matrix(c(1, 0.5, 0.5, 1), 2)
  T <- matrix(rnorm(2 * N), N) %*% chol(S)
  p <- expand.grid(person = 1:N, item = 1:4)
  dm <- c(1, 1, 2, 2)
  d2 <- list(N = N, J = 4, person = p$person, item = p$item, dm = dm, y = rbinom(nrow(p), 1, plogis(c(4, 1, 1, 4)[p$item] * T[cbind(p$person, dm[p$item])])))
  m2 <- jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    d ~ normal(0, 3, dim = J)
    r ~ uniform(-1, 1)
    t1 ~ normal(0, 1, dim = N) |> quadrature()
    t2 ~ normal(r * t1, sqrt(1 - r^2), dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * ((dm[item] == 1) * t1[person] + (dm[item] == 2) * t2[person]) - d[item], observed = TRUE)
  })
  f2 <- suppressWarnings(cond_ecm(cond_model(m2, d2), n_nodes = 5))
  expect_warning(cond_se(f2), "too coarse for the standard errors of .*Fit again with n_nodes = c\\(t1 = ")
})
