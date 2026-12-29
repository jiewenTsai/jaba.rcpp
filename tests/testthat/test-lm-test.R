# 多一項的 LM 檢定：和 birtRcpp、概似比、直接加一題的模型比

twopl <- jaba.graph::jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})
twopl_g <- jaba.graph::jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 3, dim = J)
  g ~ normal(0, 1)
  theta ~ normal(g * z, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})
long_y <- function(Y, z) birt_long_format(Y, x = z) |> (\(d) c(d[names(d) != "x"], list(z = z)))()
sim_dif <- function(N = 800, K = 6, dif = 0, impact = 0, seed = 1) {
  set.seed(seed)
  z <- rbinom(N, 1, 0.5)
  th <- rnorm(N, impact * z)
  a0 <- runif(K, 0.8, 1.8)
  eta <- sweep(outer(th, a0), 2, a0 * seq(-1, 1, length.out = K))
  eta[, 2] <- eta[, 2] + dif * z
  long_y(matrix(rbinom(N * K, 1, plogis(eta)), N), z)
}

test_that("the DIF tests of birtRcpp are reproduced, with and without impact", {
  ref <- birt_ref("tests")$lm
  d <- long_y(ref$Y, ref$z)
  check <- function(model, r, d) {
    fit <- cond_ecm(cond_model(model, d), prior = "ml", n_nodes = 61, tol = 1e-10)
    expect_equal(as.numeric(logLik(fit)), r$logLik, tolerance = 1e-6)
    x <- cond_lm_test(fit, add = y ~ delta[item] * z[person], data = if (is.null(d$z)) list(z = ref$z), information = "observed")
    expect_equal(x$test, r$test$test)
    expect_equal(x$df, r$test$df)
    expect_equal(x$statistic, r$test$statistic, tolerance = 1e-3)
    expect_equal(x$estimate, r$test$estimate, tolerance = 1e-3)
    expect_equal(x$p.holm, r$test$p.holm, tolerance = 1e-3)
    x
  }
  x <- check(twopl, ref$dif, d[names(d) != "z"])
  expect_s3_class(x, "jaba_cond_test")
  expect_output(print(x), "Lagrange multiplier test of delta\\[item\\] \\* z\\[person\\] in `y`")
  y <- check(twopl_g, ref$dif_impact, d)
  expect_output(print(y), "1 of the 6 directions carry no information")
})

test_that("conditional independence of responses and times equals birtRcpp", {
  ref <- birt_ref("tests")$independence
  for (w in c("null", "latreg", "latent", "cross")) {
    cm <- cond_model(birt_model(w), birt_data(w))
    init <- cm$values
    v <- birt_values(birt_ref("ecm")[[paste0(w, "_2pl_free")]], cm)
    init[names(v)] <- v
    fit <- cond_ecm(cm, prior = "ml", n_nodes = c(theta = 21, zeta = 3), tol = 1e-10, init = init)
    x <- cond_lm_test(fit, add = lt ~ delta[item] * y, information = "observed")
    expect_lt(max(abs(x$statistic[-1] - ref[[w]]$items$statistic)), 1e-3, label = w)
    expect_lt(max(abs(x$estimate[-1] - ref[[w]]$items$delta)), 1e-4, label = w)
    expect_equal(x$statistic[1], ref[[w]]$overall[["statistic"]], tolerance = 1e-3, label = w)
  }
})

test_that("close to the likelihood ratio, and `model` gives the same as `add`", {
  d <- sim_dif(dif = 0.6, seed = 2)
  fit <- cond_ecm(cond_model(twopl, d[names(d) != "z"]), prior = "ml", tol = 1e-10)
  x <- cond_lm_test(fit, add = y ~ delta[item] * z[person], data = list(z = d$z))
  larger <- jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 3, dim = J)
    delta ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]) + delta[item] * z[person], observed = TRUE)
  })
  fit1 <- cond_ecm(cond_model(larger, d), prior = "ml", tol = 1e-10)
  lr <- anova(fit, fit1)$Chisq[2]
  expect_lt(abs(x$statistic[1] / lr - 1), 0.03)
  m <- cond_lm_test(fit, model = larger, null = c(delta = 0), data = list(z = d$z))
  expect_equal(m$statistic, x$statistic, tolerance = 1e-8)
  # 一題一題的檢定就是只加那一題
  one <- cond_lm_test(fit, add = y ~ d2 * zi, data = list(zi = d$z[d$person] * (d$item == 2)))
  expect_equal(nrow(one), 1)
  expect_equal(one$test, "d2")
  # 資訊矩陣是數值微分，兩個模型的捨入誤差不同
  expect_equal(one$statistic, x$statistic[3], tolerance = 1e-5)
  expect_lt(abs(one$estimate - fit1$values$delta[2]), 0.1)
  # 兩個有同一個索引的新參數：一題兩個自由度
  two <- cond_lm_test(fit, add = y ~ delta[item] * z[person] + gam[item] * z[person] * theta[person], data = list(z = d$z))
  expect_equal(two$test, c("all", paste("item", 1:6)))
  expect_equal(two$df, c(12, rep(2, 6)))
  expect_true(all(two$statistic[-1] >= x$statistic[-1] - 1e-6))
})

test_that("a Rasch model against the 2PL: null values other than 0, on the log scale", {
  set.seed(4)
  z <- rep(0, 1500)
  d <- long_y(matrix(rbinom(7500, 1, plogis(outer(rnorm(1500), c(0.8, 0.9, 1, 1.1, 1.2)) + 0.3)), 1500), z)
  rasch <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = 1 * (theta[person] - b[item]), observed = TRUE)
  })
  fit <- cond_ecm(cond_model(rasch, d[names(d) != "z"]), prior = "ml", tol = 1e-10)
  x <- cond_lm_test(fit, model = twopl, null = c(a = 1))
  lr <- anova(fit, cond_ecm(cond_model(twopl, d[names(d) != "z"]), prior = "ml", tol = 1e-10))
  expect_equal(x$df[1], 5)
  expect_lt(abs(x$statistic[1] / lr$Chisq[2] - 1), 0.1)
  expect_true(all(x$estimate[-1] > 0))
  expect_error(cond_lm_test(fit, model = twopl), "null = c\\(a = 0\\)")
  expect_error(cond_lm_test(fit, model = twopl, null = c(a = 1, q = 0)), "`q`, which is not a new parameter")
  expect_error(cond_lm_test(fit, model = twopl, null = c(a = 0)), "edge of its allowed range|must be the fitted model")
  expect_error(cond_lm_test(fit, model = twopl, null = c(a = 1.2)), "must be the fitted model there")
  expect_error(cond_lm_test(fit, model = rasch), "nothing to test")
})

test_that("items without information are empty, and wrong terms stop with the reason", {
  d <- sim_dif(N = 400, impact = 0.5, seed = 3)
  fit <- cond_ecm(cond_model(twopl_g, d), prior = "ml", tol = 1e-10)
  x <- cond_lm_test(fit, add = y ~ delta[item] * z[person])
  expect_equal(x$df[1], 5)
  # 第 1 題的共變數全是 0
  y <- cond_lm_test(fit, add = y ~ delta[item] * zz, data = list(zz = d$z[d$person] * (d$item != 1)))
  expect_true(is.na(y$statistic[2]) && is.na(y$p.value[2]))
  expect_equal(y$df[1], 5)
  expect_lt(abs(y$statistic[1] - x$statistic[1]), 0.5)
  stops <- function(f, message, ...) expect_error(cond_lm_test(fit, add = f, ...), message)
  expect_error(cond_lm_test(fit), "give either the term")
  stops(x ~ delta[item], "`x` is not an observed variable")
  stops(y ~ a[item] * z[person], "has no new parameter")
  stops(y ~ d * w, "both new names.*data = list\\(w = w\\)")
  stops(y ~ delta[item] * w[person], "both new names")
  stops(y ~ delta[item] * w[person], "missing values", data = list(w = c(NA, rep(1, 399))))
  stops(y ~ delta[item] * w, "do not match", data = list(w = rep(1, 400)))
  stops(y ~ exp(delta) * z[person], "must be 0 when its new parameters are 0")
  stops(y ~ delta[group] * z[person], "index `group` of `delta` is not in the data")
  stops(y ~ delta[item] * z[person], "already a name", data = list(z = d$z))
  # 每題同樣的平移完全由 g 吸收不了（a 不同），但固定斜率時可以
  stops(y ~ 0 * delta, "no information")
  map <- cond_ecm(fit$cm)
  expect_error(cond_lm_test(map, add = y ~ delta[item] * z[person]), "posterior mode")
})

test_that("a direction that the fitted model already has is refused", {
  d <- sim_dif(N = 300, impact = 0.5, seed = 3)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    g ~ normal(0, 1)
    theta ~ normal(g * z, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, d), prior = "ml", tol = 1e-10)
  expect_error(cond_lm_test(fit, add = y ~ delta * z[person]), "already do what the new parameters would do")
})

test_that("without latent variables: the score test of glm()", {
  set.seed(8)
  x <- rnorm(150)
  z <- rnorm(150)
  y <- rbinom(150, 1, plogis(0.2 + 0.5 * x + 0.3 * z))
  m <- jaba.graph::jaba_model({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    y ~ bernoulli(logit = b0 + b1 * x, observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, list(x = x, y = y)), prior = "ml", tol = 1e-12)
  r <- cond_lm_test(fit, add = y ~ d * z, data = list(z = z))
  # logit 的觀察資訊等於期望資訊，所以就是 Rao 的分數檢定
  rao <- anova(glm(y ~ x, binomial), glm(y ~ x + z, binomial), test = "Rao")$Rao[2]
  expect_equal(r$statistic, rao, tolerance = 1e-5)
})

test_that("draws and fits with multi_normal() latent variables: marginal indices and the LM test at the default nodes", {
  set.seed(1)
  N <- 150
  J <- 4
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  E <- matrix(rnorm(2 * N), N) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
  fac <- c(1, 1, 2, 2)
  d <- list(y = rbinom(N * J, 1, plogis(1.4 * E[cbind(person, fac[item])] - c(-1, 0, 0, 1)[item])), person = person, item = item, fac = fac,
    N = N, J = J, zero = c(0, 0), I2 = diag(2), g = rep(0:1, N / 2))
  cm <- cond_model(jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    Phi ~ inv_wishart(nu = 4, Sigma = I2)
    eta ~ multi_normal(zero, cov = Phi, dim = N) |> quadrature()
    y ~ bernoulli(logit = eta[person, fac[item]] - b[item], observed = TRUE)
  }), d)
  set.seed(2)
  g <- cond_gibbs(cm, n_iter = 40, n_burn = 40)
  ll <- cond_marginal_loglik(g, n_draws = 2)
  # 第一次抽樣、前三個人，用密的格點直接加總
  v <- jaba.rcpp:::values_from_draw(cm, g, attr(ll, "draw")[1], jaba.rcpp:::draw_index(cm, colnames(g$draws)))
  z <- seq(-7, 7, length.out = 141)
  G <- as.matrix(expand.grid(z, z))
  X <- G %*% chol(v$Phi)
  hand <- vapply(1:3, \(i) {
    l <- rowSums(dnorm(G, log = TRUE)) + 2 * log(z[2] - z[1])
    for (r in which(person == i)) l <- l + dbinom(d$y[r], 1, plogis(X[, fac[item[r]]] - v$b[item[r]]), log = TRUE)
    log(sum(exp(l)))
  }, 1)
  expect_equal(unname(ll[1, 1:3]), hand, tolerance = 1e-4)
  fit <- cond_ecm(cm, prior = "ml")
  test <- cond_lm_test(fit, add = y ~ d[item] * g[person])
  expect_equal(test$df[1], 4)
  expect_true(is.finite(test$statistic[1]) && test$statistic[1] > 0)
})
