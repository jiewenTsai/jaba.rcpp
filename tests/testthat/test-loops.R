# cond_sampler()、cond_em() 與 E、M 步的零件

test_that("cond_sampler() on a normal model gives the exact posterior", {
  set.seed(1)
  y <- rnorm(30, 2, 1.5)
  # mu ~ N(0, 10^2)、變異數已知：精確的事後分配
  v <- 1.5^2
  P <- 30 / v + 1 / 100
  fit <- cond_sampler(list(mu = 0, z = c(0, 0)), data = list(y = y), n_iter = 4000, n_burn = 100, chains = 2, keep_mean = "z",
    steps = list(
      mu = function(ctx) ctx$values$mu <- rnorm(1, sum(ctx$data$y) / v / P, 1 / sqrt(P)),
      z = function(ctx) ctx$values$z <- rnorm(2, ctx$values$mu * c(1, -1), 1)))
  expect_s3_class(fit, "jaba_cond_gibbs")
  s <- summary(fit)
  mcse <- s$sd / sqrt(s$ess)
  expect_lt(abs(s$mean[1] - sum(y) / v / P), 4 * mcse[1])
  expect_lt(abs(s$sd[1] - 1 / sqrt(P)), 4 * mcse[1])
  expect_lt(max(abs(s$sd[2:3] - sqrt(1 / P + 1))), 0.05)
  expect_equal(nrow(fit$draws), 8000)
  expect_equal(fit$n_chains, 2)
  expect_equal(unname(colMeans(fit$draws[, 2:3])), fit$mean$z$mean, tolerance = 1e-10)
  expect_equal(unname(apply(fit$draws[, 2:3], 2, sd)), fit$mean$z$sd, tolerance = 1e-10)
  expect_equal(rownames(fit$mean$z), c("z[1]", "z[2]"))
})

test_that("unknown mean and variance: against the exact marginal posterior, with a MH step", {
  set.seed(5)
  y <- rnorm(25, 1, 2)
  # p(mu, 1/v) 正比於 v^-1：mu 的邊際是 t(24)
  fit <- cond_sampler(list(mu = 0, v = 1), data = list(y = y), n_iter = 8000, n_burn = 500, steps = list(
    mu = function(ctx) ctx$values$mu <- rnorm(1, mean(ctx$data$y), sqrt(ctx$values$v / 25)),
    v = function(ctx) {
      f <- \(v) sum(dnorm(ctx$data$y, ctx$values$mu, sqrt(v), log = TRUE))      # log v 上的隨機漫步，先驗 1 / v
      new <- ctx$values$v * exp(rnorm(1, 0, 0.6))
      ok <- log(runif(1)) < f(new) - f(ctx$values$v)
      if (ok) ctx$values$v <- new
      ctx$accept <- c(ok, 1)
      ctx$memory$n <- (ctx$memory$n %||% 0) + 1
      if (ctx$iter == 8500) ctx$log("n", ctx$memory$n)
    }))
  s <- summary(fit)
  expect_lt(abs(s$mean[1] - mean(y)), 4 * s$sd[1] / sqrt(s$ess[1]))
  expect_lt(abs(s$sd[1] / (sd(y) / 5 * sqrt(24 / 22)) - 1), 0.08)
  expect_lt(abs(s$mean[2] / (sum((y - mean(y))^2) / 22) - 1), 0.05)
  expect_true(fit$accept[["v"]] > 0.2 && fit$accept[["v"]] < 0.8)
  expect_equal(fit$records$n, 8500)
})

test_that("cond_sampler(): callbacks, thinning, starts per chain, stop, and messages", {
  walk <- list(x = function(ctx) ctx$values$x <- ctx$values$x + rnorm(1))
  set.seed(1)
  long <- cond_sampler(list(x = 0), walk, n_iter = 20, n_burn = 0)
  set.seed(1)
  thin <- cond_sampler(list(x = 0), walk, n_iter = 20, n_burn = 0, thin = 5)
  expect_equal(thin$draws[, 1], long$draws[c(5, 10, 15, 20), 1])
  hist <- cond_sampler(list(x = 0), walk, n_iter = 20, n_burn = 0, callbacks = cond_callback_history())
  expect_equal(hist$records$x, unname(hist$draws[, 1]))
  stopped <- cond_sampler(list(x = 0), walk, n_iter = 20, n_burn = 0, callbacks = cond_callback(on_iter_end = \(ctx) if (ctx$iter == 7) ctx$stop <- TRUE))
  expect_equal(nrow(stopped$draws), 7)
  a <- cond_sampler(list(list(x = 0), list(x = 100)), walk, n_iter = 5, n_burn = 0, chains = 2)
  expect_gt(min(a$draws[a$chain == 2, 1]) - max(a$draws[a$chain == 1, 1]), 50)
  b <- cond_sampler(\(chain) list(x = 1000 * chain), walk, n_iter = 5, n_burn = 0, chains = 2)
  expect_gt(min(b$draws[b$chain == 2, 1]), 1900)
  expect_error(cond_sampler(list(x = 0), list(function(ctx) 1)), "named list of functions")
  expect_error(cond_sampler(list(1), walk), "named list")
  expect_error(cond_sampler(list(x = 0), walk, monitor = "y"), "`y` is not")
  expect_error(cond_sampler(list(x = 0), walk, data = list(x = 1)), "in `init` and in `data`")
  expect_error(cond_sampler(list(x = 0), list(x = \(ctx) ctx$values$x <- 1:2), n_iter = 5), "length 2")
  expect_error(cond_sampler(list(x = 0), list(x = \(ctx) ctx$values$x <- NaN), n_iter = 5), "not finite")
  expect_error(cond_sampler(list(x = 0), walk, n_iter = 5, thin = 4), "fewer than 2")
})

# ---- cond_em() ------------------------------------------------------------------

em_2pl <- function(d, wrong = 1, prior = FALSE, ...) {
  grid <- cond_nodes(41)
  e_step <- function(ctx) {
    v <- ctx$values
    eta <- outer(v$a, grid$nodes) - v$a * v$b
    cond_node_weights(rowsum(d$y * eta[d$item, ] - log1p(exp(eta[d$item, ])), d$person), grid$log_weights)
  }
  cond_em(init = list(a = rep(1, d$J), b = rep(0, d$J)), data = d["y"], positive = "a", nobs = d$N,
    steps = list(
      E = function(ctx) {
        e <- e_step(ctx)
        ctx$loglik <- e$loglik
        ctx$sums <- cond_artificial_data(ctx$data$y, d$item, d$person, e$weights)
      },
      items = function(ctx) {
        new <- if (prior) cond_item_step(ctx$sums, ctx$values$a, ctx$values$b, grid$nodes) else
          cond_item_step(ctx$sums, ctx$values$a, ctx$values$b, grid$nodes, prior_a = NULL, prior_b = NULL)
        ctx$values$a <- new$a * wrong
        ctx$values$b <- new$b
      }),
    loglik = function(ctx) e_step(ctx)$loglik,
    log_prior = if (prior) function(ctx) {
      sum(dnorm(ctx$values$a, 1, 1, log = TRUE) - pnorm(0, 1, 1, lower.tail = FALSE, log.p = TRUE)) + sum(dnorm(ctx$values$b, 0, 3, log = TRUE))
    }, ...)
}

test_that("a 2PL from the pieces equals cond_ecm(), ml and map; a wrong M step warns", {
  ref <- birt_ref("vi")$irt
  d <- birt_long_format(ref$Y)
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  cm <- cond_model(m, d)
  for (prior in c(FALSE, TRUE)) {
    fit <- expect_no_warning(em_2pl(d, prior = prior))
    ecm <- cond_ecm(cm, prior = if (prior) "map" else "ml", n_nodes = 41, tol = 1e-10)
    expect_true(fit$converged)
    expect_lt(max(abs(coef(fit) - coef(ecm))), 1e-3)
    expect_lt(abs(fit$loglik - as.numeric(logLik(ecm))), 1e-4)
    expect_lt(max(abs(sqrt(diag(vcov(fit))) - cond_se(ecm)$se_vector)), 1e-3)
    expect_equal(BIC(fit), BIC(ecm), tolerance = 1e-6)
    expect_equal(attr(logLik(fit), "df"), 10)
  }
  plain <- em_2pl(d, accelerate = FALSE, max_iter = 5000)
  expect_true(all(diff(plain$objective) > -1e-8))
  fast <- em_2pl(d)
  expect_lt(fast$iterations, plain$iterations / 2)
  expect_equal(fast$loglik, plain$loglik, tolerance = 1e-6)
  w <- capture_warnings(em_2pl(d, wrong = 0.9))
  expect_match(w, "not a maximum.*a\\[", all = FALSE)
  w <- capture_warnings(em_2pl(d, wrong = 0.9, se = FALSE))
  expect_match(w, "not a maximum.*a\\[", all = FALSE)
})

test_that("cond_em() warns when the objective falls, when the log-likelihood is of another state, and when nothing moves", {
  set.seed(7)
  x <- c(rnorm(70), rnorm(30, 3))
  dens <- \(p) (1 - p) * dnorm(x) + p * dnorm(x, 3)
  run <- function(m_step, early = TRUE, ...) {
    cond_em(list(p = 0.5), data = list(x = x), loglik = \(ctx) sum(log(dens(ctx$values$p))), steps = list(
      E = function(ctx) {
        p <- ctx$values$p
        ctx$w <- p * dnorm(ctx$data$x, 3) / dens(p)
        if (early) ctx$loglik <- sum(log(dens(p)))
      },
      p = function(ctx) {
        m_step(ctx)
        if (!early) ctx$loglik <- sum(log(dens(ctx$values$p)))
      }), ...)
  }
  good <- \(ctx) ctx$values$p <- mean(ctx$w)
  fit <- expect_no_warning(run(good))
  opt <- optimize(\(p) sum(log(dens(p))), c(0, 1), maximum = TRUE, tol = 1e-10)
  expect_equal(unname(coef(fit)), opt$maximum, tolerance = 1e-5)
  h <- 1e-4
  curv <- (sum(log(dens(opt$maximum + h))) - 2 * opt$objective + sum(log(dens(opt$maximum - h)))) / h^2
  expect_equal(unname(sqrt(vcov(fit)[1, 1])), sqrt(-1 / curv), tolerance = 1e-4)
  expect_warning(run(good, early = FALSE), "Compute ctx\\$loglik in the E step")
  w <- capture_warnings(run(\(ctx) ctx$values$p <- mean(ctx$w)^3))
  expect_match(w, "went down", all = FALSE)
  w <- capture_warnings(run(\(ctx) NULL))
  expect_match(w, "did not change any parameter", all = FALSE)
  expect_match(w, "not a maximum", all = FALSE)
  expect_warning(run(good, tol = 1e-14, max_iter = 2, accelerate = FALSE), "did not converge")
  # 正的參數：log 尺度的區間，和換成無限制參數的結果一樣
  pos <- run(good, positive = "p")
  expect_equal(vcov(pos), vcov(fit), tolerance = 1e-3)
  expect_equal(unname(confint(pos)[1, ]), unname(coef(pos) * exp(c(-1, 1) * qnorm(0.975) * sqrt(vcov(pos)[1, 1]) / coef(pos))))
  expect_error(vcov(run(good, se = FALSE)), "se = TRUE")
  expect_error(BIC(fit), "nobs")
  expect_error(run(good, positive = "q"), "not in `init`")
  expect_error(cond_em(list(p = 1), list(p = \(ctx) 1)), "`loglik`")
  h <- run(good, callbacks = cond_callback_history())
  expect_equal(tail(h$records$p, 1), h$values$p, tolerance = 1e-4)
})

test_that("a parameter that the log-likelihood does not read has no standard error, with its name", {
  w <- capture_warnings(cond_em(list(m = 0, extra = 1), data = list(y = c(1, 2, 3)), loglik = \(ctx) sum(dnorm(ctx$data$y, ctx$values$m, 1, log = TRUE)),
    steps = list(m = \(ctx) ctx$values$m <- mean(ctx$data$y))))
  expect_match(w, "Look at extra", all = FALSE)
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
