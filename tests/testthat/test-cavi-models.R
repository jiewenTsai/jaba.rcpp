# cond_cavi()：下界、每個區塊的 q，與 birtRcpp 的 vi()、cond_ecm()、手算比對

cavi_model <- function(what = "2pl") {
  ref <- birt_ref("vi")
  if (what == "cross") return(cond_model(birt_model("cross"), birt_long_format(ref$cross$Y, ref$cross$lt)))
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  cond_model(m, birt_long_format(ref$irt$Y))
}

test_that("the 2PL reaches the lower bound of birtRcpp, and nothing around the solution is higher", {
  ref <- birt_ref("vi")$irt
  fit <- cond_cavi(cavi_model())
  expect_true(fit$converged)
  expect_lt(abs(tail(fit$elbo, 1) - ref$elbo), 1e-5)
  # birtRcpp 停得早一點，平均還差到 5e-4（下界低 1e-6）
  expect_gt(tail(fit$elbo, 1), ref$elbo)
  expect_lt(max(abs(coef(fit)[ref$summary$parameter] - ref$summary$mean)), 1e-3)
  expect_lt(max(abs(sqrt(diag(vcov(fit)))[ref$summary$parameter] - ref$summary$sd)), 1e-4)
  expect_gte(fit$monotone, -1e-8)
  chk <- cond_check_cavi(fit, seed = 1)
  expect_true(attr(chk, "passed"))
  expect_true(all(chk$worst[2:3] < 0, na.rm = TRUE))
  expect_output(print(fit), "too small")
  # 任意移動 q，下界都比較低
  E <- fit$frame
  bound <- \(Q) cavi_state(E, Q, E$W)$value
  Q <- fit$q
  Q$a <- cavi_q_normal(Q$a$mu, 1.3 * Q$a$sigma, E$blocks$a, Q$a)
  expect_lt(bound(Q), bound(fit$q) - 1e-3)
  s <- cond_scores(fit)
  expect_equal(s$theta, fit$eap)
  expect_equal(nrow(s), 300)
})

test_that("the response time model with variances agrees with birtRcpp and cond_ecm()", {
  ref <- birt_ref("vi")$cross
  cm <- cavi_model("cross")
  fit <- cond_cavi(cm)
  expect_true(fit$converged)
  expect_lt(abs(tail(fit$elbo, 1) - ref$elbo), 1e-4)
  s <- as.data.frame(summary(fit))
  name <- sub("sigma2", "s2", sub("lambda", "lam", ref$summary$parameter))
  at <- match(name, s$par)
  expect_false(anyNA(at))
  expect_lt(max(abs(s$mean[at] - ref$summary$mean)), 1e-3)
  expect_lt(max(abs(s$sd[at] - ref$summary$sd)), 1e-4)
  e <- ref$ecm
  e$parameter <- sub("sigma2", "s2", sub("lambda", "lam", e$parameter))
  v <- grep("^(lam|rho)", e$parameter)
  expect_lt(max(abs(coef(fit)[e$parameter[v]] - e$est[v])), 0.05)
  # 速度與能力在 q 裡有相關，每個人各有一組
  expect_equal(dim(fit$eap), c(200, 2))
  expect_equal(names(cond_scores(fit)), c("unit", "theta", "theta_se", "zeta", "zeta_se"))
})

test_that("models with a regression of the latent variables converge and agree with cond_ecm()", {
  for (w in c("latreg", "latent")) {
    cm <- cond_model(birt_model(w), birt_data(w))
    fit <- cond_cavi(cm)
    ecm <- cond_ecm(cm)
    expect_true(fit$converged)
    expect_gte(fit$monotone, -1e-8)
    v <- grep("^(b1|b2|cc|lam)", names(coef(ecm)), value = TRUE)
    expect_lt(max(abs(coef(fit)[v] - coef(ecm)[v])), 0.02)
  }
})

test_that("known parameters: the bound is the marginal log-likelihood", {
  # q 是點，所以下界沒有損失
  cm <- cavi_model()
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0) |> fix(a0)
    b ~ normal(0, 3, dim = J) |> fix(b0)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  a0 <- c(1, 1.5, 0.7, 1.2, 0.9)
  b0 <- c(-1, 0, 0.5, 1, -0.5)
  d <- c(birt_long_format(birt_ref("vi")$irt$Y), list(a0 = a0, b0 = b0))
  fit <- cond_cavi(cond_model(m, d))
  Y <- birt_ref("vi")$irt$Y
  marginal <- sum(vapply(seq_len(nrow(Y)), \(i) log(stats::integrate(function(t) vapply(t, \(x) {
    p <- stats::plogis(a0 * (x - b0))
    prod(ifelse(Y[i, ] == 1, p, 1 - p)) * stats::dnorm(x)
  }, 0), -9, 9, rel.tol = 1e-10)$value), 0))
  # 固定的元素沒有先驗；as_data = TRUE 時有
  expect_equal(tail(fit$elbo, 1), marginal, tolerance = 1e-8)
  prior <- sum(dnorm(a0, 1, 1, log = TRUE) - pnorm(0, 1, 1, lower.tail = FALSE, log.p = TRUE)) + sum(dnorm(b0, 0, 3, log = TRUE))
  m2 <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0) |> fix(a0, as_data = TRUE)
    b ~ normal(0, 3, dim = J) |> fix(b0, as_data = TRUE)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  expect_equal(tail(cond_cavi(cond_model(m2, d))$elbo, 1), marginal + prior, tolerance = 1e-8)
})

test_that("one conjugate block: q is the posterior and the bound is the log evidence", {
  set.seed(2)
  y <- rnorm(20, 1, 2)
  m <- jaba.ir::jaba_model({
    mu ~ normal(0.5, 3)
    y ~ normal(mu, 2, observed = TRUE)
  })
  fit <- cond_cavi(cond_model(m, list(y = y)))
  P <- 1 / 9 + 20 / 4
  expect_equal(unname(coef(fit)), (0.5 / 9 + sum(y) / 4) / P, tolerance = 1e-10)
  expect_equal(vcov(fit)[1, 1], 1 / P, tolerance = 1e-10)
  S <- diag(4, 20) + 9
  evidence <- -0.5 * (20 * log(2 * pi) + as.numeric(determinant(S)$modulus) + sum((y - 0.5) * solve(S, y - 0.5)))
  expect_equal(tail(fit$elbo, 1), evidence, tolerance = 1e-10)
  # 變異數、精確度與標準差的先驗：各自的事後分配都有公式或可以積分
  e <- cond_cavi(cond_model(jaba.ir::jaba_model({ v ~ inv_gamma(3, 2); y ~ normal(1, sqrt(v), observed = TRUE) }), list(y = y)))
  shape <- 3 + 10
  scale <- 2 + sum((y - 1)^2) / 2
  expect_equal(unname(coef(e)), scale / (shape - 1), tolerance = 1e-10)
  expect_equal(as.data.frame(summary(e))$upper, 1 / qgamma(0.025, shape, scale), tolerance = 1e-8)
  g <- cond_cavi(cond_model(jaba.ir::jaba_model({ t ~ gamma(3, 2); y ~ normal(1, 1 / sqrt(t), observed = TRUE) }), list(y = y)))
  dens <- \(t) exp(dgamma(t, 3, 2, log = TRUE) + vapply(t, \(s) sum(dnorm(y, 1, 1 / sqrt(s), log = TRUE)), 0) + 45)
  z <- integrate(dens, 0, 5, rel.tol = 1e-10)$value
  expect_equal(tail(g$elbo, 1), log(z) - 45, tolerance = 1e-8)
  expect_equal(unname(coef(g)), integrate(\(t) t * dens(t), 0, 5, rel.tol = 1e-10)$value / z, tolerance = 1e-6)
})

test_that("half-t priors: the standard deviation and the variance give the same q, close to the posterior", {
  set.seed(3)
  y <- rnorm(60, 0, 1.5)
  v <- cond_cavi(cond_model(jaba.ir::jaba_model({ v ~ half_t_var(3, 1); y ~ normal(0, sqrt(v), observed = TRUE) }), list(y = y)))
  s <- cond_cavi(cond_model(jaba.ir::jaba_model({ s ~ half_t(3, 1); y ~ normal(0, s, observed = TRUE) }), list(y = y)))
  expect_equal(v$q$v$shape, s$q$s$shape)
  expect_equal(v$q$v$scale, s$q$s$scale, tolerance = 1e-8)
  expect_equal(tail(v$elbo, 1), tail(s$elbo, 1), tolerance = 1e-10)
  dens <- \(s) exp(vapply(s, \(x) sum(dnorm(y, 0, x, log = TRUE)), 0) + log(2) + dt(s, 3, log = TRUE) + 100)
  z <- integrate(dens, 0.5, 4, rel.tol = 1e-10)$value
  m <- integrate(\(x) x * dens(x), 0.5, 4, rel.tol = 1e-10)$value / z
  expect_lt(abs(unname(coef(s)) - m), 0.02)
  expect_lt(tail(s$elbo, 1), log(z) - 100)
  expect_gt(tail(s$elbo, 1), log(z) - 100 - 0.1)
})

test_that("probit and binomial rows, and a person variable without quadrature()", {
  set.seed(4)
  n <- 150
  J <- 6
  d <- list(person = rep(seq_len(n), J), item = rep(seq_len(J), each = n), N = n, J = J, size = 3)
  eta <- rnorm(n)[d$person] - seq(-1, 1, length.out = J)[d$item]
  d$y <- rbinom(n * J, 1, pnorm(eta))
  d$k <- rbinom(n * J, 3, plogis(eta))
  probit <- jaba.ir::jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(probit = theta[person] - b[item], observed = TRUE)
  })
  binomial <- jaba.ir::jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    k ~ binomial(size, logit = theta[person] - b[item], observed = TRUE)
  })
  for (m in list(probit, binomial)) {
    cm <- cond_model(m, d)
    fit <- cond_cavi(cm)
    expect_true(attr(cond_check_cavi(fit, n_start = 1, seed = 1), "passed"))
    expect_lt(max(abs(coef(fit) - coef(cond_ecm(cm)))), 0.05)
    # 下界低於模型的對數證據，也就低於最大的對數概似
    expect_lt(tail(fit$elbo, 1), as.numeric(logLik(cond_ecm(cm, prior = "ml"))))
  }
  free <- jaba.ir::jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    k ~ binomial(size, logit = theta[person] - b[item], observed = TRUE)
  })
  f2 <- cond_cavi(cond_model(free, d))
  # 每個人的 q 限制成常態，下界不會比較高
  expect_lt(tail(f2$elbo, 1), tail(fit$elbo, 1) + 1e-8)
  expect_null(f2$eap)
  expect_lt(max(abs(f2$values$theta - fit$eap)), 0.1)
})

test_that("blocks and rows without a closed form are named", {
  d <- list(y = c(0, 1, 1, 0), x = c(1, 2, 3, 4), z = c(0.2, 0.4, 1.3, 2))
  refuse <- function(m, what) expect_error(cond_cavi(cond_model(m, d)), what)
  refuse(jaba.ir::jaba_model({ s ~ half_normal(1); z ~ normal(0, s, observed = TRUE) }), "`s`.*half_t")
  refuse(jaba.ir::jaba_model({ b ~ normal(0, 1); z ~ normal(exp(b) * x, 1, observed = TRUE) }), "exp\\(b\\).*`z`")
  refuse(jaba.ir::jaba_model({ b ~ normal(0, 1); z ~ normal(b * b, 1, observed = TRUE) }), "sums of products")
  refuse(jaba.ir::jaba_model({ v ~ inv_gamma(2, 2); z ~ normal(0, v, observed = TRUE) }), "`v`.*sqrt\\(v\\)")
  refuse(jaba.ir::jaba_model({ m ~ normal(0, 1); z ~ asymmetric_laplace(m, 1, 0.3, observed = TRUE) }), "rows of `z`")
  refuse(jaba.ir::jaba_model({ m ~ uniform(0, 1); z ~ normal(m, 1, observed = TRUE) }), "`m`")
  refuse(jaba.ir::jaba_model({ m ~ normal(0, 1); z ~ normal(0, exp(m), observed = TRUE) }), "`m`.*spread")
  expect_error(cond_cavi(1), "cond_model")
  expect_error(cond_cavi(cavi_model(), tol = -1), "`tol`")
  expect_warning(cond_cavi(cavi_model(), max_iter = 3), "did not converge")
})

test_that("starting values: a list, an ECM fit; labels in the names", {
  cm <- cavi_model()
  a <- cond_cavi(cm, init = list(b = rep(1, 5)))
  b <- cond_cavi(cm, init = cond_ecm(cm))
  expect_equal(coef(a), coef(b), tolerance = 1e-3)
  expect_lt(b$iterations, a$iterations + 1)
  d <- list(item = factor(rep(c("x1", "x2"), each = 10)), N = 20, J = 2, y = rnorm(20))
  m <- jaba.ir::jaba_model({ b ~ normal(0, 1, dim = J); y ~ normal(b[item], 1, observed = TRUE) })
  expect_equal(names(coef(cond_cavi(cond_model(m, d)))), c("b[x1]", "b[x2]"))
})

test_that("binomial rows with probit are refused with what works instead", {
  d <- sim_2pl(N = 20)
  m <- jaba.ir::jaba_model({
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ binomial(1, probit = theta[person] - b[item], observed = TRUE)
  })
  expect_error(cond_cavi(cond_model(m, d)), "binomial\\(\\) rows with `probit =` \\(`y`\\). Use `logit =`")
})

test_that("the other model families: the fit is a maximum, with and without collapsing", {
  set.seed(21)
  jm <- jaba.ir::jaba_model
  N <- 80
  person <- rep(seq_len(N), 5)
  t <- rnorm(N)
  z <- 1 + rbinom(N, 1, 0.5)
  long <- list(N = N, p = person, item = rep(1:5, each = N))
  S <- matrix(c(1, 0.5, 0.5, 1), 2)
  two <- matrix(rnorm(2 * N), N) %*% chol(S)
  family <- list(
    # 節點變數的部分可以是任何函數；有折點時是固定的密格點
    curve = list(jm({ a ~ normal(1, 1); b ~ normal(0, 1); s2 ~ inv_gamma(2, 1); theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ normal(b + a * exp(theta[p]), sqrt(s2), observed = TRUE) }), c(long, list(y = 0.5 + 0.8 * exp(t[person]) + rnorm(5 * N, 0, 0.5))), "cannot"),
    kink = list(jm({ a ~ normal(1, 1); b ~ normal(0, 1); s2 ~ inv_gamma(2, 1); theta ~ normal(0, 1, dim = N) |> quadrature()
      y ~ normal(b + a * abs(theta[p]), sqrt(s2), observed = TRUE) }), c(long, list(y = 0.5 + 0.8 * abs(t[person]) + rnorm(5 * N, 0, 0.5))), "cannot"),
    vector = list(jm({ b ~ normal(0, 1, dim = 5); th ~ multi_normal(c(0, 0), S, dim = N) |> quadrature()
      y ~ bernoulli(logit = th[p, dm] - b[item], observed = TRUE) }),
      c(long, list(S = S, dm = rep(c(1, 2, 1, 2, 1), each = N), y = rbinom(5 * N, 1, plogis(two[cbind(person, rep(c(1, 2, 1, 2, 1), each = N))])))), "cannot"),
    prior_mean = list(jm({ mu ~ normal(0, 1); tau ~ gamma(2, 1); theta ~ normal(mu, 1 / sqrt(tau), dim = N) |> quadrature()
      y ~ bernoulli(logit = theta[p] - d0[item], observed = TRUE) }), c(long, list(d0 = -2:2, y = rbinom(5 * N, 1, plogis(0.5 + t[person] - rep(-2:2, each = N))))), "lower"),
    polytomous = list(jm({ w ~ dirichlet(c(1, 1)); q ~ dirichlet(c(1, 1, 1), dim = 2); z ~ categorical(w, dim = N) |> enumerate()
      y ~ categorical(q[z[p], ], observed = TRUE) }),
      c(long, list(y = ifelse(z[person] == 1, sample(1:3, 5 * N, TRUE, c(0.6, 0.3, 0.1)), sample(1:3, 5 * N, TRUE, c(0.1, 0.2, 0.7))))), "same"),
    bernoulli = list(jm({ w ~ beta(1, 1); s ~ half_t(3, 1, dim = 2); z ~ bernoulli(w, dim = N) |> enumerate()
      y ~ normal(0, s[z[p] + 1], observed = TRUE) }), c(long, list(y = rnorm(5 * N, 0, c(0.5, 2)[z[person]]))), "same"),
    counts = list(jm({ w ~ beta(1, 1); z ~ bernoulli(w, dim = N) |> enumerate(); y ~ poisson(lam[z[p] + 1], observed = TRUE) }),
      c(long, list(lam = c(1, 4), y = rpois(5 * N, c(1, 4)[z[person]]))), "same"),
    lognormal = list(jm({ lam ~ normal(0, 3, dim = 5); s ~ half_t(3, 1); v ~ half_t_var(3, 1); zeta ~ normal(0, sqrt(v), dim = N) |> quadrature()
      y ~ lognormal(lam[item] - zeta[p], s, observed = TRUE) }), c(long, list(y = exp(rnorm(5 * N, 1 - 0.5 * t[person], 0.4)))), "lower"))
  for (name in names(family)) {
    cm <- cond_model(family[[name]][[1]], family[[name]][[2]])
    fit <- cond_cavi(cm)
    expect_true(fit$converged, info = name)
    expect_equal(fit$method, "cvb", info = name)
    expect_gte(min(diff(fit$elbo)), -1e-8 * abs(fit$value))
    expect_true(attr(cond_check_cavi(fit, n_start = 0), "passed"), info = name)
    V <- vcov(fit, "lr")
    expect_true(all(is.finite(V)), info = name)
    expect_gt(min(diag(V) / diag(vcov(fit))), 0.999)
    if (family[[name]][[3]] == "cannot") {
      expect_error(cond_cavi(cm, collapse = FALSE), "has no closed form|sums of products")
      next
    }
    plain <- cond_cavi(cm, collapse = FALSE)
    expect_equal(plain$method, "cavi", info = name)
    expect_gte(min(diff(plain$elbo)), -1e-8 * abs(plain$value))
    if (family[[name]][[3]] == "same") expect_equal(plain$value, fit$value, tolerance = 1e-6, info = name) else expect_lt(plain$value, fit$value)
  }
  # 平均場也給每個人的分數
  expect_equal(cond_scores(plain)$theta, as.numeric(plain$means$zeta))
})

test_that("a fit starts cond_gibbs() and cond_ecm(), with one chain or several, and classes too", {
  d <- sim_lca(N = 80)
  cm <- cond_model(model_lca, d)
  fit <- cond_cavi(cm)
  g <- cond_gibbs(cm, n_iter = 20, n_burn = 5, chains = 2, init = fit)
  expect_s3_class(g, "jaba_cond_gibbs")
  expect_true(cond_ecm(cm, init = fit)$converged)
  expect_true(cond_cavi(cm, init = g)$converged)
  expect_error(cond_simulate(fit), "takes a cond_ecm\\(\\) fit")
  expect_error(cond_cavi(cm, collapse = NA), "`collapse`")
  expect_error(cond_cavi(cond_model(jaba.ir::jaba_model({ b ~ normal(0, 1); y ~ normal(b, 1, observed = TRUE) }), list(y = 1:3 + 0)), collapse = TRUE),
    "needs a variable marked")
})

test_that("known classes stay known, and the rule of fix() is printed", {
  set.seed(2)
  known <- c(rep(1:2, 5), rep(NA, 50))
  y <- rnorm(60, c(0, 3)[ifelse(is.na(known), rep(1:2, 30), known)])
  m <- jaba.ir::jaba_model({
    w ~ dirichlet(c(1, 1))
    mu ~ normal(0, 3, dim = 2)
    z ~ categorical(w, dim = N) |> fix(known)
    y ~ normal(mu[z], 1, observed = TRUE)
  })
  expect_message(fit <- cond_cavi(cond_model(m, list(N = 60, y = y, known = known))), "do not count as data")
  expect_equal(fit$posterior$z[cbind(1:10, known[1:10])], rep(1, 10))
  expect_equal(as.integer(fit$values$z[1:10]), known[1:10])
  expect_output(print(fit), "do not count as data")
  expect_lt(fit$means$mu[1], fit$means$mu[2])
})
