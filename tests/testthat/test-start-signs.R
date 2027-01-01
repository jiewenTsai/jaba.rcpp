# cond_ecm() stops too low: a coefficient starts from the wrong sign, the parameters in the prior mean stop halfway when
# the standard deviation is 0, the standard deviation of theta keeps shrinking toward 0

# 2PL plus the response time of each item. The direction of theta is set by the positive slopes, lam is the coefficient of
# time on theta
times_data <- function(lam, seed = 1, N = 40, J = 4) {
  set.seed(seed)
  th <- rnorm(N)
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
  d$y <- rbinom(N * J, 1, plogis(c(1.2, 0.8, 1, 1.5)[d$item] * th[d$person] - c(-0.5, 0, 0.4, 0.8)[d$item]))
  d$r <- exp(rnorm(N * J, 0.4 + rep_len(lam, J)[d$item] * th[d$person], 0.6))
  d
}
m_times <- jaba.graph::jaba_model({
  a ~ lognormal(0, 0.5, dim = J)
  b ~ normal(0, 2, dim = J)
  xi ~ normal(0, 2)
  lam ~ normal(0, 1)
  sig ~ half_normal(1)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  r ~ lognormal(xi + lam * theta[person], sig, observed = TRUE)
})
# Log posterior, with theta summed out on a very fine grid
times_objective <- function(d, v) {
  t <- seq(-8, 8, length.out = 401)
  eta <- outer(v$a[d$item], t) - v$b[d$item]
  l <- plogis((2 * d$y - 1) * eta, log.p = TRUE) + dnorm(log(d$r) - v$xi - outer(rep(v$lam, length(d$r)), t), 0, v$sig, log = TRUE) - log(d$r)
  joint <- rowsum(l, d$person) + rep(dnorm(t, log = TRUE) + log(t[2] - t[1]), each = d$N)
  top <- apply(joint, 1, max)
  sum(top + log(rowSums(exp(joint - top)))) + sum(dlnorm(v$a, 0, 0.5, log = TRUE)) + sum(dnorm(c(v$b, v$xi), 0, 2, log = TRUE)) +
    dnorm(v$lam, log = TRUE) + dnorm(v$sig, log = TRUE) + log(2)
}
last <- function(fit) utils::tail(fit$objective, 1)

test_that("a coefficient that is negative in the data: the default start reaches the higher maximum", {
  d <- times_data(-0.7)
  cm <- cond_model(m_times, d)
  fit <- cond_ecm(cm)
  other <- cond_ecm(cm, init = list(lam = -0.5))
  expect_true(fit$converged)
  expect_lt(fit$values$lam, -0.4)
  expect_equal(last(fit), last(other), tolerance = 1e-7)
  expect_equal(last(fit), times_objective(d, lapply(fit$values, as.numeric)), tolerance = 1e-6)
  # A positive coefficient, ML
  up <- cond_model(m_times, times_data(0.7))
  expect_gt(cond_ecm(up)$values$lam, 0.4)
  expect_lt(cond_ecm(cond_model(m_times, times_data(-0.7, N = 200)), prior = "ml")$values$lam, -0.4)
})

test_that("the same with laplace() and an SD of theta that would go to 0", {
  d <- times_data(-0.7)
  d$G <- 5
  d$X <- outer(rep_len(1:5, d$N), 1:5, `==`) * 1
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    xi ~ normal(0, 2)
    lam ~ normal(0, 1)
    sig ~ half_normal(1)
    s ~ gamma(2, 2)
    ts ~ half_normal(1)
    u ~ normal(0, s, dim = G) |> laplace()
    theta ~ normal(X %*% u, ts, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    r ~ lognormal(xi + lam * theta[person], sig, observed = TRUE)
  }), d)
  fit <- cond_ecm(cm)
  other <- cond_ecm(cm, init = list(lam = -0.5))
  expect_true(fit$converged)
  expect_lt(fit$values$lam, -0.3)
  expect_equal(last(fit), last(other), tolerance = 1e-6)
})

test_that("only a sign that the model fixes is changed", {
  start <- function(cm, ...) {
    plan <- cond_plan(cm)
    init <- cond_start(cm, plan)
    list(from = init, to = start_signs(cm, plan, replace(ecm_setup(cm, plan, "map", NULL, TRUE), "adaptive", TRUE), init, ...))
  }
  # One coefficient per item, positive and negative: each element decides for itself
  lam <- c(0.8, -0.8, 0.7, -0.6)
  m <- jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    xi ~ normal(0, 2, dim = J)
    lam ~ normal(0, 1, dim = J)
    sig ~ half_normal(1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    r ~ lognormal(xi[item] + lam[item] * theta[person], sig, observed = TRUE)
  })
  s <- start(cond_model(m, times_data(lam, N = 150)))
  expect_equal(sign(as.numeric(s$to$lam)), sign(lam))
  expect_equal(abs(s$to$lam), abs(s$from$lam))
  # Elements in the model that do not move: skip are those for which the user gave starting values or bounds
  s <- start(cond_model(m_times, times_data(-0.7)), skip = "lam")
  expect_identical(s$to, s$from)
  # When all loadings can flip their sign, the two sides are mirror images: the starting values do not change
  m <- jaba.graph::jaba_model({
    lo ~ normal(0, 1, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = lo[item] * theta[person] - b[item], observed = TRUE)
  })
  s <- start(cond_model(m, times_data(-0.7)[c("N", "J", "person", "item", "y")]))
  expect_identical(s$to, s$from)
})

test_that("an SD of exactly 0: the parameters of the prior mean still reach the maximum", {
  set.seed(46)
  N <- 60
  J <- 5
  G <- 4
  g <- sample(G, N, TRUE)
  z <- c(-1.2, 1.4, 1.1, 1.6)
  d <- list(N = N, J = J, G = G, person = rep(1:N, J), item = rep(1:J, each = N), X = outer(g, 1:G, `==`) * 1, z = z)
  d$y <- rbinom(N * J, 1, pnorm((0.6 * z[g] + rnorm(N))[d$person] - c(0.3, -1.8, 0.9, 0.5, 1.2)[d$item]))
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    m ~ normal(0, 1)
    s ~ half_normal(1)
    u ~ normal(m * z, s, dim = G) |> laplace()
    theta ~ normal(X %*% u, 1, dim = N) |> quadrature()
    y ~ bernoulli(probit = a[item] * (theta[person] - b[item]), observed = TRUE)
  }), d)
  fit <- suppressMessages(cond_ecm(cm))
  expect_true(fit$converged)
  expect_equal(as.numeric(fit$values$s), 0)
  # s = 0: u is then m * z, and the model without laplace() has the same objective (apart from the log density of
  # half_normal(1) at 0)
  same <- cond_ecm(cond_model(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    m ~ normal(0, 1)
    theta ~ normal(m * zg, 1, dim = N) |> quadrature()
    y ~ bernoulli(probit = a[item] * (theta[person] - b[item]), observed = TRUE)
  }), c(d[c("N", "J", "person", "item", "y")], list(zg = z[g]))))
  expect_equal(last(fit), last(same) + dnorm(0, log = TRUE) + log(2), tolerance = 1e-7)
  expect_equal(as.numeric(fit$values$m), as.numeric(same$values$m), tolerance = 2e-3)
  se <- cond_se(fit)$se_vector
  expect_equal(unname(se["m"]), unname(cond_se(same)$se_vector["m"]), tolerance = 0.02)
})

# The groups differ and persons in the same group are alike: the best standard deviation of theta is 0
test_that("laplace(): the SD of theta is best at 0", {
  N <- 30
  J <- 3
  G <- 6
  best <- function(seed) {
    set.seed(seed)
    g <- rep_len(1:G, N)
    d <- list(N = N, J = J, G = G, person = rep(1:N, J), item = rep(1:J, each = N), X = outer(g, 1:G, `==`) * 1, group = g)
    d$y <- rbinom(N * J, 1, plogis(rnorm(G)[g][d$person] - c(0.2, 0.2, 0.5)[d$item]))
    fit <- cond_ecm(cond_model(jaba.graph::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      b ~ normal(0, 2, dim = J)
      s ~ gamma(2, 2)
      ts ~ half_normal(1)
      u ~ normal(0, s, dim = G) |> laplace()
      theta ~ normal(X %*% u, ts, dim = N) |> quadrature()
      y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    }), d))
    # The standard deviation is 0: theta is then u, and the Laplace approximation is computed here
    f <- function(x) {
      a <- exp(x[1:J])
      b <- x[J + 1:J]
      s <- exp(x[2 * J + 1])
      g <- d$group[d$person]
      u <- numeric(G)
      for (i in 1:50) {
        p <- plogis(a[d$item] * u[g] - b[d$item])
        h <- drop(rowsum(a[d$item]^2 * p * (1 - p), g)) + 1 / s^2
        u <- u + (drop(rowsum(a[d$item] * (d$y - p), g)) - u / s^2) / h
      }
      p <- plogis(a[d$item] * u[g] - b[d$item])
      sum(dbinom(d$y, 1, p, log = TRUE)) - sum(u^2 / s^2) / 2 - G * log(s) - sum(log(drop(rowsum(a[d$item]^2 * p * (1 - p), g)) + 1 / s^2)) / 2 +
        sum(dlnorm(a, 0, 0.5, log = TRUE)) + sum(dnorm(b, 0, 2, log = TRUE)) + dgamma(s, 2, 2, log = TRUE) + log(2) + dnorm(0, log = TRUE)
    }
    top <- -optim(unlist(c(log(fit$values$a), fit$values$b, log(fit$values$s))), \(x) -f(x), method = "BFGS", control = list(reltol = 1e-14))$value
    list(fit = fit, top = top)
  }
  x <- best(2)
  expect_true(x$fit$converged)
  expect_lt(x$fit$values$ts, 0.05)
  expect_lt(x$top - last(x$fit), 5e-4)
})

# Two normal covariates, one coefficient positive and one negative. When starting from (+, +), flipping the sign of the
# wrong one also gives a slightly higher value
test_that("two coefficients with opposite signs: the better change is taken, not the first one", {
  two <- jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    l1 ~ normal(0, 1)
    l2 ~ normal(0, 1)
    x1 ~ normal(0, 2)
    x2 ~ normal(0, 2)
    s1 ~ half_normal(1)
    s2 ~ half_normal(1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    r1 ~ normal(x1 + l1 * theta[one], s1, observed = TRUE)
    r2 ~ normal(x2 + l2 * theta[one], s2, observed = TRUE)
  })
  for (seed in c(300129, 300019, 300117)) {
    set.seed(seed)
    N <- 60
    J <- 4
    th <- rnorm(N)
    d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N), one = 1:N)
    a <- runif(J, 0.6, 1.5)
    b <- rnorm(J)
    d$y <- rbinom(N * J, 1, plogis(a[d$item] * th[d$person] - b[d$item]))
    d$r1 <- rnorm(N, 1 + 0.7 * th, 0.6)
    d$r2 <- rnorm(N, -0.7 * th, 0.6)
    cm <- cond_model(two, d)
    fit <- cond_ecm(cm)
    expect_true(fit$converged)
    expect_equal(sign(c(fit$values$l1, fit$values$l2)), c(1, -1))
    expect_equal(last(fit), last(cond_ecm(cm, init = list(l1 = 1, l2 = -1))), tolerance = 1e-7)
  }
})

test_that("a long vector of coefficients starts with the sign of every element", {
  J <- 15
  lam <- rep_len(c(0.6, -0.5, -0.7), J)
  set.seed(8)
  N <- 80
  th <- rnorm(N)
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
  d$y <- rbinom(N * J, 1, plogis(th[d$person] - rnorm(J)[d$item]))
  d$r <- rnorm(N * J, lam[d$item] * th[d$person], 0.6)
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    lam ~ normal(0, 1, dim = J)
    sig ~ half_normal(1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    r ~ normal(lam[item] * theta[person], sig, observed = TRUE)
  }), d)
  plan <- cond_plan(cm)
  init <- cond_start(cm, plan)
  to <- start_signs(cm, plan, replace(ecm_setup(cm, plan, "map", NULL, TRUE), "adaptive", TRUE), init)
  expect_equal(sign(as.numeric(to$lam)), sign(lam))
})

# Two laplace() vectors, and the best standard deviation of theta is 0
sd0_model <- function(seed) {
  set.seed(910000 + seed)
  pick <- function(...) c(...)[[sample.int(length(c(...)), 1)]]
  logit <- pick("logit", "probit") == "logit"
  N <- sample(20:45, 1)
  J <- sample(3:5, 1)
  G <- sample(4:8, 1)
  H <- 4
  g <- sample(G, N, TRUE)
  h <- sample(H, N, TRUE)
  d <- list(N = N, J = J, G = G, H = H, person = rep(1:N, J), item = rep(1:J, each = N), X = outer(g, 1:G, `==`) * 1, Z = outer(h, 1:H, `==`) * 1)
  th <- (rnorm(G) * pick(0.6, 1.2))[g] + (rnorm(H) * pick(0.3, 0.8))[h]
  e <- runif(J, 0.7, 1.5)[d$item] * th[d$person] - rnorm(J)[d$item]
  d$y <- rbinom(N * J, 1, if (logit) plogis(e) else pnorm(e))
  wide <- pick("half", "gamma") == "half"
  m <- bquote({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    s ~ .(if (wide) quote(half_normal(1)) else quote(gamma(2, 2)))
    u ~ normal(0, s, dim = G) |> laplace()
    ts ~ half_normal(1)
    s2 ~ half_normal(1)
    u2 ~ normal(0, s2, dim = H) |> laplace()
    theta ~ normal(X %*% u + Z %*% u2, ts, dim = N) |> quadrature()
    .(if (logit) quote(y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)) else
      quote(y ~ bernoulli(probit = a[item] * theta[person] - b[item], observed = TRUE)))
  })
  cond_model(do.call(jaba.graph::jaba_model, list(m)), d)
}

test_that("the SD of theta is best at 0 with two laplace() vectors: the fit stays at the maximum", {
  tops <- c(`24` = -68.75551, `52` = -95.64715, `64` = -57.88454)
  for (seed in names(tops)) {
    cm <- sd0_model(as.integer(seed))
    fit <- cond_ecm(cm)
    expect_true(fit$converged)
    expect_lt(abs(last(fit) - tops[[seed]]), 2e-4)
    # The standard deviation stops next to 0 and is still an estimated parameter
    expect_gt(fit$values$ts, 0)
    expect_lt(fit$values$ts, 0.02)
    expect_null(fit$cm$fixed$ts)
  }
})

test_that("the objective is smooth when the SD of theta is small", {
  cm <- sd0_model(29)
  fit <- cond_ecm(cm)
  setup <- fit$setup
  setup$laplace$tol <- 1e-16
  values <- fit$values
  values$ts[] <- 0.001
  value <- function(by) {
    v <- values
    v$b[1] <- v$b[1] + by
    ecm_objective(fit$cm, place_nodes(fit$cm, setup, v), v)$value
  }
  f <- vapply((0:30) * 1e-7, value, numeric(1))
  expect_lt(max(abs(diff(f))), 1e-5)
})

test_that("signs that start almost as high as the best ones are tried as well", {
  set.seed(540016)
  N <- 40
  J <- 4
  G <- 5
  g <- rep_len(1:G, N)
  th <- rnorm(G, 0, 0.7)[g] + rnorm(N, 0, 0.8)
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N), one = 1:N, G = G, X = outer(g, 1:G, `==`) * 1)
  a <- runif(J, 0.5, 1.5)
  b <- rnorm(J)
  d$y <- rbinom(N * J, 1, plogis(a[d$item] * th[d$person] - b[d$item]))
  lam <- sample(c(-1, 1), 3, TRUE) * runif(3, 0.3, 0.9)
  for (k in 1:3) d[[paste0("r", k)]] <- rnorm(N, 1 + lam[k] * th, 0.6)
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    l1 ~ normal(0, 1)
    x1 ~ normal(0, 2)
    s1 ~ half_normal(1)
    l2 ~ normal(0, 1)
    x2 ~ normal(0, 2)
    s2 ~ half_normal(1)
    l3 ~ normal(0, 1)
    x3 ~ normal(0, 2)
    s3 ~ half_normal(1)
    s ~ gamma(2, 2)
    u ~ normal(0, s, dim = G) |> laplace()
    ts ~ half_normal(1)
    theta ~ normal(X %*% u, ts, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    r1 ~ normal(x1 + l1 * theta[one], s1, observed = TRUE)
    r2 ~ normal(x2 + l2 * theta[one], s2, observed = TRUE)
    r3 ~ normal(x3 + l3 * theta[one], s3, observed = TRUE)
  }), d)
  # the best start ends at -237.002, a start that is 3.4 lower at -236.698
  fit <- suppressMessages(cond_ecm(cm))
  expect_true(fit$converged)
  expect_gt(last(fit), -236.6978)
})

test_that("a start with all coefficients of the integrated variable at 0 is tried when the data are weak", {
  set.seed(30)
  N <- 40
  J <- 3
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N), one = 1:N)
  th <- rnorm(N)
  d$y <- rbinom(N * J, 1, plogis(0.5 * th[d$person]))
  d$r <- rnorm(N, 0.2 * th)
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ half_normal(1, dim = J)
    b ~ normal(0, 2, dim = J)
    l ~ normal(0, 1)
    x ~ normal(0, 2)
    sig ~ half_normal(1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    r ~ normal(x + l * theta[one], sig, observed = TRUE)
  }), d)
  # with the starts above 0 only, the fit ends at -147.107
  fit <- suppressWarnings(suppressMessages(cond_ecm(cm)))
  expect_gt(last(fit), -146.9962)
  expect_equal(as.numeric(fit$values$a[1:2]), c(0, 0))
})

test_that("the sign of a coefficient that the data do not use is not tried", {
  cm <- cond_model(model_cfa_q, c(sim_cfa(60), list(mk = c(1, 0, 0, 1, 0, 0))))
  plan <- cond_plan(cm)
  setup <- replace(ecm_setup(cm, plan, "map", NULL, TRUE), "adaptive", TRUE)
  expect_null(attr(start_signs(cm, plan, setup, cond_start(cm, plan)), "rivals"))
})
