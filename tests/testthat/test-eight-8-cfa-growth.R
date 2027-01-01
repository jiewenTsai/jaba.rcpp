# 第 8 類：兩因素 CFA 與線性成長曲線。邊際概似是多變量常態的閉式。
# 標準誤、多個起點、兩種 Gibbs 對手寫後驗、Geweke、Heywood 要說
source(test_path("test-eight-tools.R"), local = TRUE)

cfa_eight <- jaba.graph::jaba_model({
  l ~ normal(1, 0.5, dim = J)
  nu ~ normal(0, 2, dim = J)
  psi ~ inv_gamma(3, 1, dim = J)
  Phi ~ inv_wishart(nu = 5, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N) |> quadrature()
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * l[item]) * eta[person, fac[item]], sqrt(psi[item]), observed = TRUE)
})
growth_eight <- jaba.graph::jaba_model({
  mu ~ normal(0, 3, dim = 2)
  psi ~ inv_gamma(3, 1)
  Phi ~ inv_wishart(nu = 5, Sigma = I2)
  eta ~ multi_normal(mu, cov = Phi, dim = N) |> quadrature()
  y ~ normal(eta[person, 1] + eta[person, 2] * tm[item], sqrt(psi), observed = TRUE)
})

d_inv_gamma <- \(x, a, b) a * log(b) - lgamma(a) - (a + 1) * log(x) - b / x
# 二維逆 Wishart，尺度是單位矩陣，省略常數
d_inv_wishart <- \(P, nu) if (!all(is.finite(P)) || rcond(P) < 1e-12) -Inf else -(nu + 3) / 2 * log(det(P)) - sum(diag(solve(P))) / 2
# Phi 由 Cholesky 因子的 log 對角線與下三角決定。Jacobian 是 4 L11^3 L22^2
phi_of <- \(u) tcrossprod(matrix(c(exp(u[1]), u[2], 0, exp(u[3])), 2))
phi_jac <- \(u) log(4) + 3 * u[1] + 2 * u[3]

normal_case <- function(type, N, seed) {
  set.seed(seed)
  e <- matrix(rnorm(2 * N), N) %*% chol(matrix(c(1, 0.4, 0.4, 1), 2))
  # 多變量常態的對數概似只需要平均與共變數
  gaussian <- function(Y) {
    n <- nrow(Y)
    m <- colMeans(Y)
    S <- crossprod(sweep(Y, 2, m)) / n
    function(mean, V) {
      R <- tryCatch(chol(V), error = \(e) NULL)
      if (is.null(R)) return(-Inf)
      K <- chol2inv(R)
      -n / 2 * (ncol(Y) * log(2 * pi) + 2 * sum(log(diag(R))) + sum(K * S) + drop(crossprod(m - mean, K %*% (m - mean))))
    }
  }
  if (type == "cfa") {
    fac <- rep(1:2, each = 3)
    mk <- c(1, 0, 0, 1, 0, 0)
    free <- which(mk == 0)
    # 第 5 題的負荷是負的
    Y <- sweep(e[, fac], 2, c(1, 0.8, 1.2, 1, -0.7, 0.9), `*`) + matrix(rnorm(6 * N, 0, 0.7), N)
    ll <- gaussian(Y)
    # x：自由的負荷 4、截距 6、殘差變異 6、Phi 的三個元素
    f <- function(x) {
      if (any(x[11:16] <= 0)) return(-Inf)
      B <- matrix(0, 6, 2)
      B[cbind(1:6, fac)] <- replace(mk, free, x[1:4])
      ll(x[5:10], B %*% matrix(x[c(17, 18, 18, 19)], 2) %*% t(B) + diag(x[11:16]))
    }
    list(cm = cond_model(cfa_eight, c(eight_long(Y), list(fac = fac, mk = mk, I2 = diag(2), zero = c(0, 0)))), Y = Y, f = f, p = 19,
      nat = \(u) c(u[1:10], exp(u[11:16]), phi_of(u[17:19])[c(1, 2, 4)]),
      pick = \(v) c(v$l[free], v$nu, v$psi, matrix(v$Phi, 2)[c(1, 2, 4)]), start = c(1, 1, -1, 1, numeric(15)),
      prior = \(u) sum(dnorm(u[1:4], 1, 0.5, log = TRUE)) + sum(dnorm(u[5:10], 0, 2, log = TRUE)) + sum(d_inv_gamma(exp(u[11:16]), 3, 1) + u[11:16]) +
        d_inv_wishart(phi_of(u[17:19]), 5) + phi_jac(u[17:19]),
      names = c(sprintf("l[%d]", free), sprintf("nu[%d]", 1:6), sprintf("psi[%d]", 1:6), "Phi[1,1]", "Phi[2,1]", "Phi[2,2]"),
      draw = \(v) list(l = rnorm(6, 0, 1.5), nu = rnorm(6, 0, 2), psi = exp(rnorm(6)), Phi = array(tcrossprod(matrix(rnorm(4), 2)) + diag(0.1, 2), dim(v$Phi))))
  } else {
    tm <- 0:3
    B <- cbind(1, tm)
    Y <- sweep(e, 2, c(1, 0.4), `*`) %*% t(B) + rep(2 - 0.5 * tm, each = N) + matrix(rnorm(4 * N, 0, 0.6), N)
    ll <- gaussian(Y)
    # x：兩個平均、殘差變異、Phi 的三個元素
    f <- \(x) if (x[3] <= 0) -Inf else ll(drop(B %*% x[1:2]), B %*% matrix(x[c(4, 5, 5, 6)], 2) %*% t(B) + diag(x[3], 4))
    list(cm = cond_model(growth_eight, c(eight_long(Y), list(tm = tm, I2 = diag(2)))), Y = Y, f = f, p = 6, start = numeric(6),
      nat = \(u) c(u[1:2], exp(u[3]), phi_of(u[4:6])[c(1, 2, 4)]),
      pick = \(v) c(v$mu, v$psi, matrix(v$Phi, 2)[c(1, 2, 4)]),
      prior = \(u) sum(dnorm(u[1:2], 0, 3, log = TRUE)) + d_inv_gamma(exp(u[3]), 3, 1) + u[3] + d_inv_wishart(phi_of(u[4:6]), 5) + phi_jac(u[4:6]),
      names = c("mu[1]", "mu[2]", "psi", "Phi[1,1]", "Phi[2,1]", "Phi[2,2]"),
      draw = \(v) list(mu = rnorm(2, 0, 3), psi = exp(rnorm(1)), Phi = array(tcrossprod(matrix(rnorm(4), 2)) + diag(0.1, 2), dim(v$Phi))))
  }
}

test_that("CFA and growth curve: maximum and standard errors (multivariate normal likelihood)", {
  for (type in c("cfa", "growth")) {
    k <- normal_case(type, N = 100, seed = 51)
    expect_no_warning(fit <- cond_ecm(k$cm, prior = "ml", tol = 1e-11))
    top <- expect_eight_top(fit, k$f, k$pick, type)
    expect_equal(top, eight_climb(\(u) k$f(k$nat(u)), k$start)$value, tolerance = 1e-8, label = type)
  }
})

test_that("growth curve: six starts reach the maximum of the multivariate normal likelihood", {
  k <- normal_case("growth", N = 100, seed = 51)
  best <- eight_climb(\(u) k$f(k$nat(u)), k$start)$value
  expect_eight_starts(k$cm, k$f, k$pick, k$draw, best, "growth", n_ok = 4)
})

test_that("CFA: starts, also with the wrong signs, reach the maximum of the multivariate normal likelihood", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  for (N in c(60, 200)) {
    k <- normal_case("cfa", N = N, seed = 51)
    best <- eight_climb(\(u) k$f(k$nat(u)), k$start)$value
    expect_eight_starts(k$cm, k$f, k$pick, k$draw, best, paste("cfa", N), n = 8, n_ok = 5)
  }
})

test_that("CFA and growth curve: the Gibbs sampler has the hand-written posterior", {
  skip_on_cran()
  for (type in c("cfa", "growth")) {
    k <- normal_case(type, N = 150, seed = 52)
    ref <- eight_posterior(\(u) k$f(k$nat(u)) + k$prior(u), k$start, \(u) stats::setNames(k$nat(u), k$names), n = 20000)
    set.seed(1)
    plain <- cond_gibbs(k$cm, n_iter = 6000, n_burn = 1000, monitor = setdiff(k$cm$est_vars, "eta"))
    expect_eight_posterior(plain$draws, ref, type)
  }
})

test_that("growth curve: collapse = TRUE has the hand-written posterior", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  k <- normal_case("growth", N = 150, seed = 52)
  ref <- eight_posterior(\(u) k$f(k$nat(u)) + k$prior(u), k$start, \(u) stats::setNames(k$nat(u), k$names), n = 20000)
  set.seed(1)
  merged <- cond_gibbs(k$cm, n_iter = 1500, n_burn = 500, collapse = TRUE, n_weights = 0)
  expect_eight_posterior(merged$draws, ref, "collapse = TRUE")
})

test_that("CFA: a Heywood case is reported", {
  # 每個因素兩題有關、一題無關的小樣本：第 1 題的殘差變異最好是 0
  set.seed(53)
  f <- rnorm(60)
  Y <- cbind(f, 0.5 * f + rnorm(60, 0, 0.9), 0.45 * f + rnorm(60, 0, 0.9))
  one <- jaba.graph::jaba_model({
    l ~ normal(1, 1, dim = J, lower = 0)
    nu ~ normal(0, 2, dim = J)
    psi ~ inv_gamma(3, 1, dim = J)
    eta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ normal(nu[item] + l[item] * eta[person], sqrt(psi[item]), observed = TRUE)
  })
  # 手寫概似：殘差變異越接近 0 越高
  S <- crossprod(scale(Y, scale = FALSE)) / 60
  ll <- \(p1) max(vapply(list(c(0.5, 0.4), c(0.8, 0.8)), \(l0) -optim(c(l0, log(c(0.8, 0.8))), \(u) {
    l <- c(sqrt(S[1, 1] - p1), u[1:2])
    V <- tcrossprod(l) + diag(c(p1, exp(u[3:4])))
    30 * (3 * log(2 * pi) + log(det(V)) + sum(solve(V) * S))
  }, method = "BFGS")$value, 1))
  skip_if_not(ll(1e-4) > ll(0.05) && ll(0.05) > ll(0.3), "no Heywood case in these data")
  r <- eight_run(cond_ecm(cond_model(one, eight_long(Y)), prior = "ml", max_iter = 300))
  expect_true(!r$value$converged || length(r$warnings) > 0)
})

test_that("Geweke: CFA and growth curve with short chains reproduce the prior", {
  skip_on_cran()
  # 二次動差的 z 檢定要四階動差存在，見 test-mvn.R
  cfa <- jaba.graph::jaba_model({
    l ~ normal(1, 0.5, dim = J)
    nu ~ normal(0, 1, dim = J)
    psi ~ inv_gamma(6, 3, dim = J)
    Phi ~ inv_wishart(nu = 12, Sigma = S)
    eta ~ multi_normal(zero, cov = Phi, dim = N)
    y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * l[item]) * eta[person, fac[item]], sqrt(psi[item]), observed = TRUE)
  })
  growth <- jaba.graph::jaba_model({
    mu ~ normal(0, 1, dim = 2)
    psi ~ inv_gamma(6, 3)
    Phi ~ inv_wishart(nu = 12, Sigma = S)
    eta ~ multi_normal(mu, cov = Phi, dim = N)
    y ~ normal(eta[person, 1] + eta[person, 2] * tm[item], sqrt(psi), observed = TRUE)
  })
  set.seed(54)
  d <- list(y = rnorm(20), person = rep(1:5, 4), item = rep(1:4, each = 5), N = 5, S = diag(9, 2))
  expect_lt(max(abs(cond_geweke(cond_model(cfa, c(d, list(J = 4, fac = c(1, 1, 2, 2), mk = c(1, 0, 1, 0), zero = c(0, 0)))), n_iter = 6000, n_forward = 10000)$z)), z_max)
  expect_lt(max(abs(cond_geweke(cond_model(growth, c(d, list(tm = 0:3))), n_iter = 6000, n_forward = 10000)$z)), z_max)
})
