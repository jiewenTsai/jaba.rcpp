# E 步與 M 步的零件（R/em_blocks.R）

test_that("an M step from the pieces, inside cond_fit(), gives the solution of cond_ecm(), ml and map", {
  d <- birt_long_format(birt_ref("vi")$irt$Y)
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  cm <- cond_model(m, d)
  grid <- cond_nodes(41)
  for (prior in c("ml", "map")) {
    items <- function(ctx) {
      sums <- cond_artificial_data(ctx$data$y, ctx$data$item, ctx$data$person, ctx$weights)
      ctx$values[c("a", "b")] <- if (prior == "map") cond_item_step(sums, ctx$values$a, ctx$values$b, ctx$nodes[, 1]) else
        cond_item_step(sums, ctx$values$a, ctx$values$b, ctx$nodes[, 1], prior_a = NULL, prior_b = NULL)
    }
    s <- set_step(cond_setup(cm, "ecm", prior = prior, n_nodes = 41, tol = 1e-10), "items", items, replaces = c("a", "b"))
    expect_identical(cond_steps(s)$update, c("E", "custom"))
    fit <- expect_no_warning(cond_fit(s))
    ecm <- cond_ecm(cm, prior = prior, n_nodes = 41, tol = 1e-10)
    expect_true(fit$converged)
    expect_lt(max(abs(coef(fit) - coef(ecm))), 1e-3)
    # E 步的零件算出來的邊際對數概似
    v <- fit$values
    eta <- outer(v$a, grid$nodes) - v$a * v$b
    e <- cond_node_weights(rowsum(d$y * eta[d$item, ] - log1p(exp(eta[d$item, ])), d$person), grid$log_weights)
    expect_lt(abs(e$loglik - as.numeric(logLik(ecm))), 1e-4)
  }
})

test_that("the pieces of the E step and the M step", {
  g <- cond_nodes(15)
  expect_equal(sum(g$weights * g$nodes^4), 3)
  g2 <- cond_nodes(7, 2)
  expect_equal(dim(g2$nodes), c(49, 2))
  expect_equal(sum(g2$weights * g2$nodes[, 1]^2 * g2$nodes[, 2]^2), 1)
  # 權重與邊際概似：和直接加總相同
  set.seed(1)
  ll <- matrix(-rexp(3 * 15, 0.01), 3)
  e <- cond_node_weights(ll, g$log_weights)
  expect_equal(e$person_loglik, log(drop(exp(ll) %*% g$weights)))
  expect_equal(rowSums(e$weights), rep(1, 3))
  expect_equal(cond_node_weights(ll, matrix(g$log_weights, 3, 15, byrow = TRUE)), e)
  expect_equal(cond_expected_pg(0), 0.25)
  expect_equal(cond_expected_pg(c(-2, 2), 3), rep(3 * tanh(1) / 4, 2))
  # 人工資料：逐格加總，跳過缺失
  y <- c(1, 0, NA, 1, 1, 0)
  item <- c(1, 1, 1, 2, 2, 2)
  person <- c(1, 2, 3, 1, 2, 3)
  s <- cond_artificial_data(y, item, person, e$weights)
  expect_equal(s$n, rbind(e$weights[1, ] + e$weights[2, ], colSums(e$weights)))
  expect_equal(s$r, rbind(e$weights[1, ], e$weights[1, ] + e$weights[2, ]))
  # M 步不會讓期望的對數後驗下降，反覆做到最大值
  N <- 400
  th <- rnorm(N)
  a0 <- c(1.2, 0.6, 2)
  b0 <- c(-0.5, 0.3, 1)
  W <- outer(th, g$nodes, \(t, x) dnorm(x, t, 0.5))
  W <- W / rowSums(W)
  d <- list(item = rep(1:3, each = N), person = rep(1:N, 3))
  s <- cond_artificial_data(rbinom(3 * N, 1, plogis(a0[d$item] * (th[d$person] - b0[d$item]))), d$item, d$person, W)
  for (prior in c(TRUE, FALSE)) {
    pr <- if (prior) list(c(1, 1), c(0, 3)) else list(NULL, NULL)
    q <- function(a, b) {
      eta <- outer(a, g$nodes) - a * b
      rowSums(s$r * eta - s$n * log1p(exp(eta))) + if (prior) dnorm(a, 1, 1, log = TRUE) + dnorm(b, 0, 3, log = TRUE) else 0
    }
    x <- list(a = rep(1, 3), b = rep(0, 3))
    for (i in 1:400) {
      new <- cond_item_step(s, x$a, x$b, g$nodes, pr[[1]], pr[[2]])
      expect_true(all(q(new$a, new$b) >= q(x$a, x$b) - 1e-9))
      x <- new
    }
    best <- t(vapply(1:3, \(j) optim(c(1, 0), \(u) -q(replace(x$a, j, u[1]), replace(x$b, j, u[2]))[j], method = "BFGS",
      control = list(reltol = 1e-14))$par, numeric(2)))
    expect_lt(max(abs(cbind(x$a, x$b) - best)), 1e-4)
  }
  expect_error(cond_artificial_data(c(0, 2), c(1, 1), c(1, 2), W), "0, 1 or NA")
  expect_error(cond_node_weights(ll, 1:3), "nodes")
  expect_error(cond_item_step(s, 1, 1, g$nodes), "one number per item")
})
