# Bayesian lasso: the double_exponential() prior. The CM step of ECM is a soft threshold, Gibbs is a scale mixture of
# normals

model_lasso_toy <- jaba.graph::jaba_model({
  d ~ double_exponential(0, s, dim = J)
  y ~ normal(d[item], 1, observed = TRUE)
})

sim_lasso_toy <- function(seed = 1) {
  set.seed(seed)
  J <- 6
  n <- 20
  d <- c(0, 0, 0, 0.8, -1.2, 0.15)
  item <- rep(seq_len(J), each = n)
  list(y = d[item] + stats::rnorm(J * n), item = item, J = J, s = 0.05)
}

test_that("lasso blocks are planned and the ECM step is the soft threshold", {
  dd <- sim_lasso_toy()
  cm <- cond_model(model_lasso_toy, dd)
  plan <- cond_plan(cm)
  expect_equal(plan$d$update, "lasso")
  expect_lt(cond_check_conditionals(cm, plan)[["d"]], 1e-8)
  fit <- cond_ecm(cm, prior = "map", tol = 1e-12)
  n <- tabulate(dd$item)
  ybar <- as.numeric(tapply(dd$y, dd$item, mean))
  # Exact solution: argmax -n (d - ybar)^2 / 2 - |d| / s = S(ybar, 1 / (s n))
  expect_equal(fit$values$d, sign(ybar) * pmax(abs(ybar) - 1 / (dd$s * n), 0), tolerance = 1e-10)
  expect_true(any(fit$values$d == 0))
  ml <- cond_ecm(cm, prior = "ml", tol = 1e-12)
  expect_equal(ml$values$d, ybar, tolerance = 1e-10)
})

test_that("Gibbs lasso matches the posterior mean by numerical integration", {
  skip_if(!identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  dd <- sim_lasso_toy(2)
  dd$s <- 0.2
  cm <- cond_model(model_lasso_toy, dd)
  set.seed(9)
  g <- cond_gibbs(cm, n_iter = 6000, n_burn = 500)
  n <- tabulate(dd$item)
  ybar <- as.numeric(tapply(dd$y, dd$item, mean))
  grid <- seq(-4, 4, length.out = 40001)
  exact <- vapply(seq_len(dd$J), \(j) {
    lp <- stats::dnorm(grid, ybar[j], 1 / sqrt(n[j]), log = TRUE) - abs(grid) / dd$s
    w <- exp(lp - max(lp))
    sum(w * grid) / sum(w)
  }, numeric(1))
  draws <- g$draws[, sprintf("d[%d]", seq_len(dd$J))]
  bse <- apply(draws, 2, \(x) sd(colMeans(matrix(x, 100))) / sqrt(ncol(matrix(x, 100))))
  expect_lt(max(abs(colMeans(draws) - exact) / bse), 4.5)
})

# DIF lasso: item shifts delta[item] for the focal group, with theta integrated out
model_dif_lasso <- jaba.graph::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  delta ~ double_exponential(0, s, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person] - b[item] - foc[person] * delta[item], observed = TRUE)
})

test_that("DIF lasso: monotone ECM, exact zeros, and a local maximum of the MAP objective", {
  set.seed(4)
  N <- 1000
  J <- 8
  a <- stats::runif(J, 0.8, 1.8)
  b <- stats::rnorm(J)
  dif <- c(0, 0, 0, 0, 0, 0, 1.2, -1.2)
  foc <- rep(0:1, each = N / 2)
  th <- stats::rnorm(N)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  y <- stats::rbinom(N * J, 1, stats::plogis(a[item] * th[person] - b[item] - foc[person] * dif[item]))
  dd <- list(y = y, person = person, item = item, foc = foc, N = N, J = J, s = 0.05)
  cm <- cond_model(model_dif_lasso, dd)
  fit <- cond_ecm(cm, prior = "map", tol = 1e-10, max_iter = 2000)
  expect_true(fit$converged)
  expect_gt(min(diff(fit$objective)), -1e-8)
  expect_true(all(fit$values$delta[1:6] == 0))
  # The penalty shrinks the DIF (1.2 to between 0.4 and 0.8), but not to 0
  expect_true(all(abs(fit$values$delta[7:8]) > 0.2))
  # When any delta moves a little to either side, the marginal MAP objective does not get higher
  obj <- \(v) jaba.rcpp:::ecm_objective(cm, fit$setup, v)$value
  f0 <- obj(fit$values)
  for (j in seq_len(J)) for (h in c(-1e-3, 1e-3)) {
    v <- fit$values
    v$delta[j] <- v$delta[j] + h
    expect_lte(obj(v), f0 + 1e-9)
  }
})

test_that("cond_se() gives NA for lasso elements shrunk exactly to mu", {
  dd <- sim_lasso_toy()
  fit <- cond_ecm(cond_model(model_lasso_toy, dd), prior = "map", tol = 1e-12)
  s <- cond_se(fit)
  zero <- fit$values$d == 0
  expect_true(any(zero))
  expect_true(all(is.na(s$se$d[zero])))
  # Non-zero elements: the quadratic part is exact, the curvature is n_j, the standard error 1 / sqrt(20)
  expect_equal(s$se$d[!zero], rep(1 / sqrt(20), sum(!zero)), tolerance = 1e-4)
})
