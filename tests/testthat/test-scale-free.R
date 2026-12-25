# 步長、起始值、收斂的檢查與標準誤都不看參數的單位（R/scale.R、R/stationary.R）

last <- function(f) utils::tail(f$objective, 1)

test_that("differences below the rounding error count as 0", {
  # 目標函數是 1e10，元素只讓它動 1e-8：差分是捨入誤差
  f <- \(u) 1e10 - 1e-8 * u^2
  d <- diff_pair(f, 1, f(1), 1e-4)
  expect_identical(c(d$grad, d$hess), c(0, 0))
  g <- \(u) -(u - 3)^2
  d <- diff_pair(g, 1, g(1), 1e-4)
  expect_equal(c(d$grad, d$hess), c(4, -2), tolerance = 1e-6)
  expect_equal(newton_move(d$grad, d$hess, 1, c(-Inf, Inf)), 2, tolerance = 1e-6)
  # 往上彎的地方仍然往上坡走；一步有上限，離得遠時相對於目前的值
  expect_gt(newton_move(1, 2, 0, c(-Inf, Inf)), 0)
  expect_equal(newton_move(1e6, -1, 0, c(-Inf, Inf)), 5)
  expect_equal(newton_move(1e6, -1, 100, c(-Inf, Inf)), 500)
  expect_equal(newton_move(1e6, -1, 100, c(0, Inf)), 5)
})

test_that("four forms of a random intercept agree with lme4 in every unit from the default start", {
  skip_if_not_installed("lme4")
  set.seed(9)
  G <- 60
  g <- rep(1:G, 8)
  y0 <- 2 + 0.5 * rnorm(G)[g] + rnorm(G * 8)
  r <- lme4::lmer(y0 ~ 1 + (1 | g), REML = FALSE)
  forms <- list(
    noncentred = jaba.ir::jaba_model({
      mu ~ normal(0, 10 * S)
      se ~ half_normal(5 * S)
      su ~ normal(0, 5 * S)
      z ~ normal(0, 1, dim = G) |> quadrature()
      y ~ normal(mu + su * z[g], se, observed = TRUE)
    }),
    log_sd = jaba.ir::jaba_model({
      mu ~ normal(0, 10 * S)
      ls ~ normal(0, 50)
      lu ~ normal(0, 50)
      u ~ normal(0, exp(lu), dim = G) |> quadrature()
      y ~ normal(mu + u[g], exp(ls), observed = TRUE)
    }),
    flat = jaba.ir::jaba_model({
      mu ~ flat()
      se ~ half_flat()
      su ~ half_flat()
      u ~ normal(mu, su, dim = G) |> quadrature()
      y ~ normal(u[g], se, observed = TRUE)
    })
  )
  for (S in c(1, 30, 1e5, 1e-5)) for (nm in names(forms)) {
    f <- cond_ecm(cond_model(forms[[nm]], list(y = S * (y0 + 100), g = g, G = G, S = S)), prior = "ml")
    expect_true(f$converged, label = paste(nm, S))
    expect_equal(last(f) + length(y0) * log(S), as.numeric(stats::logLik(r)), tolerance = 1e-7, label = paste(nm, S))
  }
})

test_that("far starting values of a Poisson and a log-sd regression reach the glm and lm maximum", {
  set.seed(1)
  x <- rnorm(300)
  y <- rpois(300, exp(1 + 0.5 * x))
  m <- jaba.ir::jaba_model({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    y ~ poisson(log = b0 + b1 * x, observed = TRUE)
  })
  cm <- cond_model(m, list(y = y, x = x))
  r <- stats::glm(y ~ x, family = stats::poisson, epsilon = 1e-12)
  for (b in list(c(50, 20), c(100, 0), c(-20, 40))) {
    f <- cond_ecm(cm, prior = "ml", init = list(b0 = b[1], b1 = b[2]))
    expect_true(f$converged)
    expect_equal(last(f), as.numeric(stats::logLik(r)), tolerance = 1e-9)
  }
  yn <- 1 + x + rnorm(300, 0, 0.4)
  mn <- jaba.ir::jaba_model({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    l0 ~ normal(0, 100)
    y ~ normal(b0 + b1 * x, exp(l0), observed = TRUE)
  })
  cm <- cond_model(mn, list(y = yn, x = x))
  for (l0 in c(-7, 20)) {
    f <- cond_ecm(cm, prior = "ml", init = list(l0 = l0))
    expect_true(f$converged)
    expect_equal(last(f), as.numeric(stats::logLik(stats::lm(yn ~ x))), tolerance = 1e-9)
  }
})

test_that("standard errors are right for a covariate far from 0", {
  set.seed(1)
  x <- rnorm(400)
  y <- rbinom(400, 1, stats::plogis(0.3 + x))
  m <- jaba.ir::jaba_model({
    b0 ~ normal(0, 2)
    b1 ~ normal(0, 2)
    y ~ bernoulli(logit = b0 + b1 * x, observed = TRUE)
  })
  r <- stats::glm(y ~ x, family = stats::binomial, epsilon = 1e-14)
  for (shift in c(0, 100, 1e4)) {
    f <- cond_ecm(cond_model(m, list(y = y, x = x + shift)), prior = "ml")
    expect_true(f$converged)
    expect_equal(last(f), as.numeric(stats::logLik(r)), tolerance = 1e-9)
    expect_equal(cond_se(f)$se$b1, summary(r)$coefficients[2, 2], tolerance = 2e-3)
  }
})

test_that("asymmetric Laplace models get no standard errors, and the message says where to find them", {
  set.seed(2)
  y <- rnorm(80, 3)
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 10)
    s ~ half_normal(5)
    y ~ asymmetric_laplace(mu, s, 0.5, observed = TRUE)
  })
  f <- suppressWarnings(cond_ecm(cond_model(m, list(y = y))))
  expect_warning(s <- cond_se(f), "cond_gibbs")
  expect_true(all(is.na(s$se_vector)))
})

test_that("a small residual is not an unbounded likelihood, a class on one point is", {
  set.seed(1)
  x <- rnorm(60)
  m <- jaba.ir::jaba_model({
    b0 ~ normal(0, 10)
    b1 ~ normal(0, 10)
    s ~ half_normal(1)
    y ~ normal(b0 + b1 * x, s, observed = TRUE)
  })
  for (s in c(1e-3, 1e-7, 1e-9)) {
    y <- 1 + 2 * x + s * rnorm(60)
    f <- expect_no_warning(cond_ecm(cond_model(m, list(y = y, x = x)), prior = "ml"))
    expect_true(f$converged)
    expect_equal(f$values$s, sqrt(mean(stats::resid(stats::lm(y ~ x))^2)), tolerance = 1e-3)
  }
  p <- stats::plogis(c(rnorm(70), rnorm(30, 4, 0.5)) / 3)
  mb <- jaba.ir::jaba_model({
    w ~ dirichlet(rep(2, 2))
    z ~ categorical(w, dim = N) |> enumerate()
    mu ~ uniform(0, 1, dim = 2)
    k ~ half_normal(50, dim = 2)
    y ~ beta_proportion(mu[z], k[z], observed = TRUE)
  })
  init <- list(w = c(0.5, 0.5), mu = c(0.6, max(p)), k = c(3, 1e6))
  f <- suppressWarnings(cond_ecm(cond_model(mb, list(y = p, N = 100)), prior = "ml", init = init))
  expect_false(f$converged)
  expect_identical(f$unbounded, "y")
})

test_that("a fixed grid moves with the prior sd (asymmetric Laplace random intercept in units of 1e4)", {
  set.seed(9)
  G <- 30
  g <- rep(1:G, 8)
  y0 <- 2 + 0.8 * rnorm(G)[g] + 0.4 * (rexp(G * 8) - rexp(G * 8))
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 10 * S)
    s ~ half_normal(5 * S)
    su ~ half_normal(5 * S)
    u ~ normal(0, su, dim = G) |> quadrature()
    y ~ asymmetric_laplace(mu + u[g], s, 0.5, observed = TRUE)
  })
  fit <- \(S) suppressWarnings(cond_ecm(cond_model(m, list(y = S * y0, g = g, G = G, S = S)), prior = "ml", n_nodes = 121))
  a <- fit(1)
  b <- fit(1e4)
  expect_true(a$converged && b$converged)
  expect_equal(last(b) + length(y0) * log(1e4), last(a), tolerance = 1e-3)
  expect_equal(b$values$su / 1e4, a$values$su, tolerance = 0.05)
  expect_gt(a$values$su, 0.4)
})
