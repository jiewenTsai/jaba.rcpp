# cond_lm_test() 的資料：共變數的長度與順序、兩個觀測變數的列怎麼對、期望資訊

irt <- jaba.graph::jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

rt_set <- function(N = 300, J = 4, seed = 1, effect = 0) {
  set.seed(seed)
  th <- rnorm(N)
  ze <- 0.3 * th + rnorm(N, 0, 0.3)
  b <- seq(-1, 1, length.out = J)
  y <- matrix(rbinom(N * J, 1, plogis(outer(th, b, "-"))), N)
  lt <- matrix(rnorm(N * J, 3 + effect * y - ze, 0.4), N)
  raw <- data.frame(id = sprintf("P%03d", N:1), y, exp(lt))
  names(raw)[-1] <- c(paste0("q", 1:J), paste0("t", 1:J))
  raw
}
rt_long <- function(raw, J = 4) cond_data(paste0("q", 1:J), time = paste0("t", 1:J), id = "id", data = raw)

test_that("a covariate of the persons needs one value per person, in the order of the model", {
  raw <- rt_set()
  raw[5, 2:9] <- NA
  d <- suppressMessages(rt_long(raw))
  fit <- cond_ecm(cond_model(irt, d), prior = "ml")
  set.seed(2)
  z <- rnorm(300)
  test <- \(z, ...) cond_lm_test(fit, add = y ~ delta[item] * z[person], data = list(z = z), information = "observed", ...)
  expect_error(test(z), "`z` has 300 values, and `person` goes from 1 to 299")
  expect_error(test(z), "units without data are not in the model")
  right <- test(z[-5])
  named <- setNames(z, raw$id)[-5]
  expect_equal(test(rev(named))$statistic, right$statistic)
  expect_error(test(setNames(z[-5], c("nobody", raw$id[-(1:2)]))), "names of `z` are not the labels of `person`")
  larger <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    delta ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item] + delta[item] * z[person], observed = TRUE)
  })
  by_model <- \(z) cond_lm_test(fit, model = larger, null = c(delta = 0), data = list(z = z), information = "observed")
  expect_error(by_model(z), "`z` has 300 values")
  expect_equal(by_model(rev(named))$statistic, right$statistic, tolerance = 1e-6)
})

test_that("the rows of responses and times are paired by person and item", {
  raw <- rt_set()
  model <- rt_model("cross")
  test <- \(raw, ...) {
    fit <- cond_ecm(cond_model(model, suppressMessages(rt_long(raw))), prior = "ml")
    cond_lm_test(fit, ..., information = "observed")
  }
  raw$q1[3] <- NA
  raw$t4[90] <- NA
  expect_message(x <- test(raw, add = lt ~ delta[item] * y), "1198 of the 1199 rows of `lt` have a value of `y`")
  # 手動對好的同一件事
  d <- suppressMessages(rt_long(raw))
  k <- match(paste(d$person_t, d$item_t), paste(d$person, d$item))
  yt <- ifelse(is.na(k), 0, d$y[k])
  hand <- test(raw, add = lt ~ delta[item_t] * yt, data = list(yt = yt))
  expect_equal(x$statistic, hand$statistic, tolerance = 1e-8)
  expect_equal(x$test, c("all", paste0("delta[q", 1:4, "]")))
  # 少兩格的結果和完整資料差不多；列錯開時不會
  full <- test(rt_set(), add = lt ~ delta[item] * y)
  expect_lt(max(abs(x$estimate[-1] - full$estimate[-1])), 0.05)
})

test_that("rows that cannot be paired are refused", {
  raw <- rt_set()
  raw$q1[3] <- NA
  raw$t4[90] <- NA
  d <- suppressMessages(rt_long(raw))
  names(d)[names(d) == "person_t"] <- "who"
  names(d)[names(d) == "item_t"] <- "task"
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    lam ~ normal(0, 10, dim = J)
    s2 ~ inv_gamma(2, 1, dim = J)
    v ~ inv_gamma(2, 1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    zeta ~ normal(0, sqrt(v), dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    lt ~ normal(lam[task] - zeta[who], sqrt(s2[task]), observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, unclass(d)), prior = "ml")
  expect_error(cond_lm_test(fit, add = lt ~ delta[task] * y), "cannot tell which belong together")
  larger <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    lam ~ normal(0, 10, dim = J)
    s2 ~ inv_gamma(2, 1, dim = J)
    v ~ inv_gamma(2, 1)
    delta ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    zeta ~ normal(0, sqrt(v), dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    lt ~ normal(lam[task] - zeta[who] + delta[task] * y, sqrt(s2[task]), observed = TRUE)
  })
  expect_error(cond_lm_test(fit, model = larger, null = c(delta = 0)), "row by row")
})

# 標準常態的積分節點（Golub-Welsch）
statmod_nodes <- function(n) {
  e <- eigen(local({
    A <- matrix(0, n, n)
    A[cbind(1:(n - 1), 2:n)] <- A[cbind(2:n, 1:(n - 1))] <- sqrt(1:(n - 1))
    A
  }), symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}

test_that("the expected information is the sum over all response patterns", {
  set.seed(4)
  N <- 400
  K <- 3
  z <- rep(0:1, N / 2)
  b <- c(-0.5, 0, 0.7)
  Y <- matrix(rbinom(N * K, 1, plogis(outer(rnorm(N), b, "-") + 0.4 * z %o% c(0, 1, 0))), N)
  d <- list(N = N, J = K, person = rep(1:N, K), item = rep(1:K, each = N), y = as.vector(Y))
  fit <- cond_ecm(cond_model(irt, d), prior = "ml", tol = 1e-10)
  set.seed(9)
  u <- .Random.seed
  x <- cond_lm_test(fit, add = y ~ delta[item] * z[person], data = list(z = z))
  expect_identical(.Random.seed, u)
  expect_identical(attr(x, "information_type"), "expected")
  expect_equal(cond_lm_test(fit, add = y ~ delta[item] * z[person], data = list(z = z))$statistic, x$statistic)
  # 手寫：8 個組型，兩組，參數 (b, delta)
  gh <- statmod_nodes(41)
  pats <- as.matrix(expand.grid(0:1, 0:1, 0:1))
  logp <- function(par, g) {
    P <- plogis(outer(gh$x, par[1:3], "-") + rep(par[4:6] * g, each = length(gh$x)))
    log(apply(pats, 1, \(p) sum(gh$w * apply(P, 1, \(q) prod(q^p * (1 - q)^(1 - p))))))
  }
  par <- c(fit$values$b, 0, 0, 0)
  scores <- lapply(0:1, \(g) vapply(1:6, \(j) {
    e <- replace(numeric(6), j, 1e-4)
    (logp(par + e, g) - logp(par - e, g)) / 2e-4
  }, numeric(8)))
  I <- Reduce(`+`, lapply(1:2, \(g) sum(z == g - 1) * crossprod(scores[[g]] * exp(logp(par, g - 1) / 2))))
  key <- Y %*% c(1, 2, 4) + 1
  U <- colSums(do.call(rbind, lapply(1:2, \(g) scores[[g]][key[z == g - 1], , drop = FALSE])))
  exact <- drop(U %*% solve(I, U))
  expect_equal(x$statistic[1], exact, tolerance = 0.05)
  # 接近概似比
  larger <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    delta ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item] + delta[item] * z[person], observed = TRUE)
  })
  lr <- anova(fit, cond_ecm(cond_model(larger, c(d, list(z = z))), prior = "ml", tol = 1e-10))$Chisq[2]
  expect_equal(x$statistic[1], lr, tolerance = 0.1)
})

test_that("cond_model() checks the names and the length of a covariate", {
  raw <- rt_set()
  d <- rt_long(raw)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    g ~ normal(0, 1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] + g * z[person] - b[item], observed = TRUE)
  })
  z <- setNames(seq(-1, 1, length.out = 300), raw$id)
  add <- \(z) c(unclass(d), list(z = z))
  expect_silent(cond_model(m, add(z), coords = attr(d, "coords")))
  expect_error(cond_model(m, add(rev(z)), coords = attr(d, "coords")), "names of `z` are the labels of `theta` in another order")
  expect_message(cond_model(m, add(c(z, 1, 2))), "`z` has 302 values, and `person` has 300")
})
