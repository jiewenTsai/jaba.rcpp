# 標籤（cm$labels）、留下來的模型與資料（cm$source）、Gibbs 結果裡的 cm

items <- c("item01", "item02", "item03")

label_data <- function(N = 60, seed = 1) {
  set.seed(seed)
  person <- rep(seq_len(N), times = 3)
  item <- rep(1:3, each = N)
  y <- stats::rbinom(3 * N, 1, stats::plogis(stats::rnorm(N)[person] - c(-0.5, 0, 0.5)[item]))
  list(y = y, person = person, item = factor(items[item]), N = N, J = 3)
}

model_label <- jaba.graph::jaba_model({
  b ~ normal(0, 2, dim = J)
  s ~ half_normal(1)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = s * theta[person] - b[item], observed = TRUE)
})

test_that("a factor index gives the names of the elements in every method", {
  cm <- cond_model(model_label, label_data())
  expect_equal(cm$labels$b, list(items))
  fit <- cond_ecm(cm)
  full <- c("b[item01]", "b[item02]", "b[item03]", "s")
  expect_equal(names(coef(fit)), full)
  expect_equal(summary(fit)$par, full)
  expect_equal(dimnames(vcov(fit)), list(full, full))
  expect_equal(rownames(confint(fit)), full)
  g <- cond_gibbs(cm, n_iter = 10, n_burn = 10)
  expect_equal(colnames(g$draws)[1:5], c(full, "theta[1]"))
  expect_equal(summary(g)$par[1:4], full)
  gc <- cond_gibbs(cm, n_iter = 10, n_burn = 10, collapse = TRUE)
  expect_equal(colnames(gc$draws), full)
  # 值的順序與沒有標籤的模型相同，名稱是編號
  d <- label_data()
  d$item <- as.integer(d$item)
  plain <- cond_ecm(cond_model(model_label, d))
  expect_equal(names(coef(plain)), c("b[1]", "b[2]", "b[3]", "s"))
  expect_equal(unname(coef(plain)), unname(coef(fit)))
})

test_that("coords names the dimensions, for vectors and matrices", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = "item")
    L ~ normal(0, 1, dim = c("item", "time"))
    y ~ normal(b[item] + L[item, time], 1, observed = TRUE)
  })
  d <- list(y = c(0.3, -0.2, 0.5, 0.1), item = c("item01", "item02", "item01", "item02"), time = c(1, 1, 2, 2))
  cm <- cond_model(m, d, coords = list(item = items[1:2], time = 1:2))
  expect_equal(names(coef(cond_ecm(cm)))[1:3], c("b[item01]", "b[item02]", "L[item01,1]"))
  expect_equal(elem_names("L", 4, cm), c("L[item01,1]", "L[item02,1]", "L[item01,2]", "L[item02,2]"))
})

test_that("elem_names() without labels numbers the elements", {
  expect_equal(elem_names("s", 1), "s")
  expect_equal(elem_names("a", 3), c("a[1]", "a[2]", "a[3]"))
  # 一軸有標籤、另一軸沒有：沒有的那一軸用編號
  cm <- list(labels = list(L = list(c("x", "y"), NULL)), values = list(L = matrix(0, 2, 2)))
  expect_equal(elem_names("L", 4, cm), c("L[x,1]", "L[y,1]", "L[x,2]", "L[y,2]"))
  # 長度對不上時不用標籤
  expect_equal(elem_names("L", 3, cm), c("L[1]", "L[2]", "L[3]"))
})

test_that("messages use the labels", {
  cm <- cond_model(model_label, label_data())
  expect_equal(cond_plan(cm)$b$labels, c("b[item01]", "b[item02]", "b[item03]"))
  expect_equal(block_names(cond_plan(cm)$b), c("b[item01]", "b[item02]", "b[item03]"))
  expect_equal(block_names(list(var = "p", n_elem = 3), 2), c("p[1]", "p[2]"))
})

test_that("cm$source builds the same model again, with other data or one more term", {
  d <- label_data()
  cm <- cond_model(model_label, d)
  expect_identical(cm$source$data, d)
  again <- rebuild_model(cm)
  expect_equal(coef(cond_ecm(again)), coef(cond_ecm(cm)))
  # 前 20 個人
  few <- lapply(d[c("y", "person", "item")], \(x) x[d$person <= 20])
  small <- rebuild_model(cm, data = c(few, N = 20))
  expect_equal(length(small$values$theta), 20)
  # 多一項：item 2 的難度隨 z 改變
  m1 <- add_term(cm$source$model, "y", quote(delta[item] * z[person]), before = quote(delta ~ normal(0, 1, dim = J)))
  expect_equal(deparse1(m1$expr[[5]]), "delta ~ normal(0, 1, dim = J)")
  expect_equal(deparse1(m1$expr[[6]]),
    "y ~ bernoulli(logit = s * theta[person] - b[item] + delta[item] * z[person], observed = TRUE)")
  big <- rebuild_model(cm, data = list(z = rep(0:1, 30)), model = m1, values = list(b = c(1, 2, 3)))
  expect_equal(big$est_vars, c("b", "s", "theta", "delta"))
  expect_equal(as.numeric(big$values$b), c(1, 2, 3))
  expect_equal(elem_names("delta", 3, big), c("delta[item01]", "delta[item02]", "delta[item03]"))
  # 名稱不撞到資料與模型
  expect_equal(fresh_name(cm, "delta"), "delta")
  expect_equal(fresh_name(cm, "b"), "b_")
  expect_error(add_term(cm$source$model, "zz", quote(x)), "no declaration of `zz`")
})

test_that("add_term() finds the argument by name and looks through pipes", {
  m <- jaba.graph::jaba_model({
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ normal(theta[person], sd = 1, observed = TRUE)
  })
  m1 <- add_term(m, "theta", quote(g * x))
  expect_match(deparse1(m1$expr[[2]]), "normal(0 + g * x, 1, dim = N)", fixed = TRUE)
  m2 <- add_term(m, "y", quote(u), arg = "sd")
  expect_match(deparse1(m2$expr[[3]]), "normal(theta[person], sd = 1 + u, observed = TRUE)", fixed = TRUE)
  expect_error(add_term(m, "y", quote(u), arg = "rate"), "no argument `rate`")
})

test_that("a Gibbs result keeps the model, once for all chains", {
  cm <- cond_model(model_label, label_data())
  one <- cond_gibbs(cm, n_iter = 5, n_burn = 5)
  expect_identical(one$cm$est_vars, cm$est_vars)
  two <- cond_gibbs(cm, n_iter = 5, n_burn = 5, chains = 2)
  expect_s3_class(two$cm, "jaba_cond")
  expect_equal(sum(names(two) == "cm"), 1)
  setup <- cond_setup(cm, "gibbs", chains = 2)
  expect_s3_class(cond_fit(setup, n_iter = 5, n_burn = 5)$cm, "jaba_cond")
  expect_s3_class(cond_gibbs(cm, n_iter = 5, n_burn = 5, collapse = TRUE)$cm, "jaba_cond")
})
