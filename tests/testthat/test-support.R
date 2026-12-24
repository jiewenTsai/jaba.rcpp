# 支援表：表外的寫法在 cond_model() 停下來，訊息有使用者的變數名稱與替代的做法

expect_refused <- function(model, data, ...) {
  for (pattern in c(...)) expect_error(suppressMessages(cond_model(model, data)), pattern)
}

test_that("what the engines cannot compute stops in cond_model() with the user's names", {
  y <- c(0.3, -0.2, 1.1, 0.4)
  g <- c(1, 2, 1, 2)
  M <- jaba.ir::jaba_model
  expect_refused(M({ slope ~ normal(0, 1) |> cut(); y ~ normal(slope, 1, observed = TRUE) }), list(y = y), "`slope`", "cut\\(\\)", "jaba.torch")
  expect_refused(M({ b ~ normal(0, 1, dim = 2) |> tie(c(1, 1)); y ~ normal(b[g], 1, observed = TRUE) }), list(y = y, g = g), "`b`", "tie\\(\\)")
  expect_refused(M({ lt ~ random_walk(1, 1, dim = 4); y ~ normal(lt, 1, observed = TRUE) }), list(y = y), "`lt`", "random_walk", "jaba.torch")
  expect_refused(M({ e ~ ar1(0.5, 1, dim = 4); y ~ normal(e, 1, observed = TRUE) }), list(y = y), "`e`", "ar1")
  expect_refused(M({ st ~ markov(p0, P, dim = 4) |> enumerate(); y ~ normal(mu[st], 1, observed = TRUE) }),
    list(y = y, p0 = c(0.5, 0.5), P = diag(2), mu = c(0, 1)), "`st`", "markov", "jaba.rtmb")
  expect_refused(M({ R ~ lkj_corr(2, dim = 2); Y ~ multi_normal(m0, sd = m1, corr = R, observed = TRUE) }),
    list(Y = matrix(y, 2), m0 = c(0, 0), m1 = c(1, 1)), "`R`", "lkj_corr", "inv_wishart")
  expect_refused(M({ m ~ normal(0, 1); y ~ loglik(-(y - m)^2 / 2, observed = TRUE) }), list(y = y), "`y`", "loglik", "cond_distribution")
  expect_refused(M({ m ~ normal(0, 1); y ~ mixture(normal(m, 1), normal(0, 3), weights = c(0.5, 0.5), observed = TRUE) }),
    list(y = y), "mixture", "enumerate")
  expect_refused(M({ k ~ poisson(2, dim = 4); y ~ normal(k, 1, observed = TRUE) }), list(y = y), "`k`", "poisson", "categorical")
  expect_refused(M({ k ~ binomial(3, 0.5, dim = 4); y ~ normal(k, 1, observed = TRUE) }), list(y = y), "`k`", "binomial")
  expect_refused(M({ k ~ negative_binomial(3, 0.5, dim = 4); y ~ normal(k, 1, observed = TRUE) }), list(y = y), "`k`", "negative_binomial")
  expect_refused(M({ m ~ normal(0, 1); y ~ poisson(exp(m), observed = TRUE) |> censor(upper = 2) }), list(y = c(0, 1, 2, 2)), "`y`", "censor")
})

test_that("a bound that depends on an unknown: exact in Gibbs, refused for ECM", {
  m <- jaba.ir::jaba_model({
    b1 ~ normal(0, 1)
    b2 ~ normal(0, 1, lower = b1)
    y ~ normal(b1 + b2, 1, observed = TRUE)
  })
  y <- c(0.5, -0.4, 0.3, 0.1)
  cm <- cond_model(m, list(y = y))
  expect_error(cond_setup(cm, "ecm"), "`b2`.*unknown")
  g <- seq(-5, 5, 0.02)
  w <- outer(g, g, \(a, b) dnorm(a) * ifelse(b > a, dnorm(b) / pnorm(a, lower.tail = FALSE), 0) * exp(-2 * (a + b - mean(y))^2))
  ref <- c(sum(w * g), sum(t(w) * g)) / sum(w)
  set.seed(1)
  s <- summary(cond_gibbs(cm, n_iter = 8000, n_burn = 500))
  expect_lt(max(abs(s$mean - ref) / (s$sd / sqrt(s$ess))), 4)
})

test_that("the table and the densities agree", {
  s <- cond_support()
  expect_setequal(names(s), c("name", "gibbs_observed", "ecm_observed", "gibbs_unknown", "ecm_unknown", "note"))
  yes <- support_table$ir[support_table$observed == "yes" | support_table$unknown == "yes"]
  here <- c(names(dist_table), "dcat", "ddirch", "dmnorm", mat_dists, ordinal_dists)
  expect_true(all(yes %in% here))
  # 模型語言的每個分配都在表上
  expect_true(all(setdiff(names(getFromNamespace("dsl_dists", "jaba.ir")), s$name) == character()))
  expect_true(all(nzchar(s$note[s$gibbs_observed == "no" | s$gibbs_unknown == "no"])))
})

test_that("the help page shows the table of the code", {
  rd <- test_path("../../man/cond_support.Rd")
  skip_if_not(file.exists(rd), "man/ is not here")
  # roxygen 把 `x` 寫成 \\code{x}
  plain <- function(x) trimws(gsub("\\\\code\\{([^}]*)\\}", "`\\1`", x))
  text <- plain(readLines(rd))
  for (what in c("distributions", "modifiers")) expect_equal(setdiff(plain(unlist(strsplit(support_rd(what), "\n"))), text), character())
})
