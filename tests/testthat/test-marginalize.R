# 幾個區塊一起抽、把潛在變數積分掉、cut（R/marginalize.R、R/plan.R）

model_speed <- jaba.ir::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  lam ~ normal(0, 1, dim = J)
  rho ~ normal(0, 1, dim = J)
  cc ~ normal(0, 1)
  theta ~ normal(0, 1, dim = N)
  zeta ~ normal(cc * theta, 0.5, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(lam[item] - zeta[person] - rho[item] * theta[person], 0.6, observed = TRUE)
})

test_that("joint and marginalized draws match the augmented joint density", {
  cm <- cond_model(model_speed, sim_2pl(N = 25, J = 4))
  plans <- list(
    cond_plan(cm, joint = list(c("lam", "rho"))),
    cond_plan(cm, joint = list(c("lam", "zeta"))),
    cond_plan(cm, marginalize = list(theta = "zeta")),
    cond_plan(cm, marginalize = list(cc = "zeta")),
    cond_plan(cm, joint = list(c("lam", "rho")), marginalize = list(lam = "zeta", theta = "zeta")))
  set.seed(1)
  for (p in plans) expect_lt(max(cond_check_conditionals(cm, p)), tol_constant_spread)
  # 每人一個 theta 與一個 zeta：純量運算；題目參數與 zeta：矩陣
  expect_false(is.null(attr(plans[[3]], "groups")[[1]]$match))
  expect_null(attr(plans[[4]], "groups")[[1]]$match)
  expect_output(print(plans[[5]]), "marginalized: lam + rho with zeta summed out, then zeta", fixed = TRUE)
})

test_that("a normal model has its closed-form posterior, and every group is drawn", {
  set.seed(3)
  d <- list(N = 12, J = 3, person = rep(1:12, 3), item = rep(1:3, each = 12), y = stats::rnorm(36, 1))
  m <- jaba.ir::jaba_model({
    lam ~ normal(0, 1, dim = J)
    tau ~ normal(0, 1, dim = N)
    y ~ normal(lam[item] - tau[person], 0.5, observed = TRUE)
  })
  cm <- cond_model(m, d)
  A <- cbind(outer(d$item, 1:3, `==`) + 0, -(outer(d$person, 1:12, `==`) + 0))
  Q <- crossprod(A) / 0.25 + diag(15)
  mu <- solve(Q, crossprod(A, d$y) / 0.25)
  V <- solve(Q)
  # 一次抽全部參數，所以抽樣互相獨立
  for (p in list(cond_plan(cm, joint = list(c("lam", "tau"))), cond_plan(cm, marginalize = list(lam = "tau")))) {
    set.seed(4)
    f <- cond_gibbs(cm, p, n_iter = 20000, n_burn = 1, moves = FALSE)
    expect_lt(max(abs(colMeans(f$draws) - mu) / sqrt(diag(V) / 20000)), 4)
    expect_lt(max(abs(stats::cov(f$draws) - V)), 0.02)
    expect_lt(abs(stats::cor(f$draws[-1, 1], f$draws[-20000, 1])), 0.03)
  }
  # 兩組各抽各的：每個變數每次掃描都有動
  cm <- cond_model(model_speed, sim_2pl(N = 25, J = 4))
  p <- cond_plan(cm, joint = list(c("lam", "rho")), marginalize = list(lam = "zeta", theta = "zeta"))
  f <- cond_gibbs(cm, p, n_iter = 20, n_burn = 5, moves = FALSE)
  expect_true(all(apply(f$draws, 2, \(x) all(diff(x) != 0))))
})

test_that("limits and fixed elements hold in a joint draw", {
  m <- jaba.ir::jaba_model({
    lam ~ normal(0, 1, dim = J, lower = 0)
    g ~ normal(0, 1) |> fix(0.3)
    h ~ normal(0, 1)
    y ~ normal(lam[item] + g * x + h, 1, observed = TRUE)
  })
  set.seed(1)
  d <- list(J = 3, item = rep(1:3, 10), x = stats::rnorm(30), y = stats::rnorm(30, -0.5))
  cm <- cond_model(m, d)
  f <- cond_gibbs(cm, cond_plan(cm, joint = list(c("lam", "g", "h"))), n_iter = 200, n_burn = 10, moves = FALSE)
  expect_true(all(f$draws[, "g"] == 0.3))
  expect_gte(min(f$draws[, 1:3]), 0)
  # 和逐一抽樣相同的後驗
  one <- summary(cond_gibbs(cm, n_iter = 8000, n_burn = 100))
  all <- summary(cond_gibbs(cm, cond_plan(cm, joint = list(c("lam", "g", "h"))), n_iter = 8000, n_burn = 100))
  z <- (one$mean - all$mean) / sqrt(one$sd^2 / one$ess + all$sd^2 / all$ess)
  expect_lt(max(abs(z[one$par != "g"])), 4)
})

test_that("cut: the times do not change the abilities", {
  d <- sim_2pl(N = 40, J = 5)
  cm <- cond_model(model_rt, d)
  p <- cond_plan(cm, cut = list(theta = "log_t"))
  expect_output(print(p), "cut: theta is drawn without the declaration of log_t", fixed = TRUE)
  set.seed(1)
  expect_lt(max(cond_check_conditionals(cm, p)), tol_constant_spread)
  moved <- lapply(jaba:::group_moves(cm, p), \(m) c(m$t, names(m$coef)))
  expect_false("theta" %in% unlist(moved))
  # theta 與 b 的分配就是只用作答的那個模型的後驗
  only_y <- jaba.ir::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  set.seed(2)
  s1 <- summary(cond_gibbs(cm, p, n_iter = 6000, monitor = c("b", "theta")))
  s2 <- summary(cond_gibbs(cond_model(only_y, d), n_iter = 6000, monitor = c("b", "theta")))
  expect_lt(max(abs(s1$mean - s2$mean) / sqrt(s1$sd^2 / s1$ess + s2$sd^2 / s2$ess)), 4)
  full <- summary(cond_gibbs(cm, n_iter = 2000, monitor = "theta"))
  expect_gt(max(abs(full$mean - s1$mean[-(1:5)])), 0.2)
  expect_error(cond_ecm(cm, p), "no objective function to maximize")
  expect_error(cond_geweke(cm, p), "has none")
})

test_that("requests that are not possible are refused with the names", {
  cm <- cond_model(model_2pl, sim_2pl(N = 20, J = 3))
  expect_error(cond_plan(cm, joint = list(c("a", "theta"))), "in `y` they multiply each other", fixed = TRUE)
  expect_error(cond_plan(cm, joint = list(c("a", "bb"))), "`bb` is not a block of the model. Did you mean `b`?", fixed = TRUE)
  expect_error(cond_plan(cm, marginalize = list(a = "theta")), "multiply each other")
  expect_error(cond_plan(cm, cut = list(b = "theta")), "does not read `b`; these do: y", fixed = TRUE)
  expect_error(cond_plan(cm, cut = "y"), "named list")
  cm <- cond_model(model_prec, sim_2pl(N = 20, J = 3))
  expect_error(cond_plan(cm, joint = list(c("tau", "beta"))), "`tau` is a gamma block", fixed = TRUE)
  expect_error(cond_plan(cm, joint = list(c("beta", "b"), c("b", "theta"))), "`b` is in two groups", fixed = TRUE)
  expect_error(cond_gibbs(cond_model(model_2pl, sim_2pl(N = 20, J = 3)), cond_plan(cond_model(model_2pl, sim_2pl(N = 20, J = 3)), joint = list(c("a", "b"))),
    collapse = TRUE), "not used with collapse = TRUE")
})
