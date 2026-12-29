# 題目參數的聯合步驟（R/item_step.R）

item_names <- function(p) vapply(Filter(\(g) g$kind == "item", attr(p, "groups")), `[[`, "", "name")

test_that("the plan pairs the slope and the difficulty or intercept of an item", {
  d <- sim_2pl(N = 30, J = 4)
  expect_equal(item_names(cond_plan(cond_model(model_2pl, d))), "a + b")
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 0.5, dim = J, lower = 0)
    d ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(probit = a[item] * theta[person] + d[item], observed = TRUE)
  })
  p <- cond_plan(cond_model(m, d))
  expect_equal(item_names(p), "a + d")
  expect_output(print(p), "together: a + d (one proposal per item", fixed = TRUE)
  # 沒有鑑別度、關掉、或已經在使用者的一組裡
  expect_length(item_names(cond_plan(cond_model(model_rt, d))), 0)
  expect_length(item_names(cond_plan(cond_model(model_2pl, d), joint = FALSE)), 0)
  # mh = "rw"（產生的程式也是這樣）只有使用者要求的那一組
  steps <- \(p, ...) cond_steps(cond_setup(cond_model(model_2pl, d), "gibbs", p, ...))$update
  p <- cond_plan(cond_model(model_2pl, d))
  expect_true("item" %in% steps(p))
  expect_false("item" %in% steps(p, mh = "rw"))
  expect_true("item" %in% steps(cond_plan(cond_model(model_2pl, d), joint = list(c("b", "a"))), mh = "rw"))
})

test_that("the target of the item step is the joint density without augmentation variables", {
  set.seed(1)
  d <- sim_2pl(N = 30, J = 4)
  d$n <- rep(3, length(d$y))
  d$k <- stats::rbinom(length(d$y), 3, 0.6)
  models <- list(model_2pl,
    jaba.graph::jaba_model({
      a ~ normal(1, 0.5, dim = J)
      b ~ normal(0, 1.5, dim = J, upper = 3)
      theta ~ normal(0, 1, dim = N)
      y ~ bernoulli(probit = a[item] * (theta[person] - b[item]), observed = TRUE)
    }),
    jaba.graph::jaba_model({
      a ~ normal(1, 0.5, dim = J)
      b ~ normal(0, 1.5, dim = J)
      theta ~ normal(0, 1, dim = N)
      k ~ binomial(n, logit = 0.3 + a[item] * theta[person] - b[item], observed = TRUE)
    }))
  for (m in models) expect_lt(cond_check_conditionals(cond_model(m, d))[["a + b"]], tol_constant_spread)
})

# 能力已知時，每題的 (a, b) 是二維積分，格點算得出來
grid_moments <- function(y, x, link) {
  a <- seq(0.01, 6, length.out = 500)
  b <- seq(-12, 6, length.out = 700)
  lp <- outer(a, b, Vectorize(\(a, b) sum(link((2 * y - 1) * a * (x - b), log.p = TRUE)) +
    stats::dnorm(a, 1, 1, log = TRUE) + stats::dnorm(b, 0, 3, log = TRUE)))
  w <- exp(lp - max(lp))
  w <- w / sum(w)
  ma <- sum(rowSums(w) * a)
  mb <- sum(colSums(w) * b)
  c(ma, mb, sqrt(sum(rowSums(w) * (a - ma)^2)), sqrt(sum(colSums(w) * (b - mb)^2)))
}

test_that("easy items: the posterior is that of a grid, and the chain moves", {
  skip_on_cran()
  set.seed(4)
  x <- stats::rnorm(40)
  d <- list(x = x, y = c(rep(1, 38), 0, 1, stats::rbinom(40, 1, stats::plogis(x))), person = rep(1:40, 2), item = rep(1:2, each = 40), J = 2)
  for (link in c("logit", "probit")) {
    m <- if (link == "probit") jaba.graph::jaba_model({
      a ~ normal(1, 1, dim = J, lower = 0)
      b ~ normal(0, 3, dim = J)
      y ~ bernoulli(probit = a[item] * (x[person] - b[item]), observed = TRUE)
    }) else jaba.graph::jaba_model({
      a ~ normal(1, 1, dim = J, lower = 0)
      b ~ normal(0, 3, dim = J)
      y ~ bernoulli(logit = a[item] * (x[person] - b[item]), observed = TRUE)
    })
    set.seed(5)
    s <- summary(cond_gibbs(cond_model(m, d), n_iter = 4000, n_burn = 500))
    row.names(s) <- s$par
    for (j in 1:2) {
      g <- grid_moments(d$y[d$item == j], x, if (link == "logit") stats::plogis else stats::pnorm)
      e <- s[sprintf(c("a[%d]", "b[%d]"), j), ]
      expect_lt(max(abs(e$mean - g[1:2]) / (e$sd / sqrt(e$ess))), 4)
      expect_true(all(e$sd / g[3:4] > 0.85 & e$sd / g[3:4] < 1.15))
      expect_gt(min(e$ess), 300)
    }
  }
})

test_that("fixed elements stay, and cond_fit() gives the draws of cond_gibbs()", {
  d <- sim_2pl(N = 40, J = 4)
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 0.5, dim = J, lower = 0) |> fix(c(1, NA, NA, NA))
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  cm <- cond_model(m, d)
  set.seed(1)
  f <- cond_gibbs(cm, n_iter = 50, n_burn = 20)
  expect_true(all(f$draws[, "a[1]"] == 1))
  expect_gt(f$accept[["a + b"]], 0.3)
  set.seed(1)
  expect_identical(cond_fit(cond_setup(cm, "gibbs"), n_iter = 50, n_burn = 20)$draws, f$draws)
})
