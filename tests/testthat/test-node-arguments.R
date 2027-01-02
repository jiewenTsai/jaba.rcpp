# A latent variable or a class inside cutpoints, slopes or max(): the value differs at each node. The values to compare
# with are direct integrals or sums
na_n <- 30L
na_j <- 5L
set.seed(8)
na_d <- list(person = rep(1:na_n, na_j), item = rep(1:na_j, each = na_n), N = na_n, J = na_j, a2 = c(3, 2), n_cat = 3L)
na_d$y <- sample(3L, na_n * na_j, TRUE)
na_d$x <- stats::rbinom(na_n * na_j, 1, 0.5)

pcm_ll <- function(y, eta, k, a = 1) {
  z <- cbind(0, a * (eta - k[, 1]), a * (2 * eta - k[, 1] - k[, 2]))
  z[cbind(seq_along(y), y)] - log(rowSums(exp(z)))
}
grm_ll <- function(y, eta, k) {
  cp <- cbind(0, stats::plogis(k - eta), 1)
  log(cp[cbind(seq_along(y), y + 1)] - cp[cbind(seq_along(y), y)])
}
# Sum over a standard normal theta (trapezoidal rule) and over the classes; ll(theta, z) is the log-likelihood of each row
marginal <- function(ll, w = 1, grid = seq(-8, 8, length.out = 161)) {
  L <- 0
  for (k in seq_along(w)) for (t in grid) {
    L <- L + w[k] * exp(rowsum(ll(t, k), na_d$person)[, 1] + stats::dnorm(t, log = TRUE)) * (grid[2] - grid[1])
  }
  sum(log(L))
}
class_marginal <- function(ll, w) sum(log(Reduce(`+`, lapply(seq_along(w), \(k) w[k] * exp(rowsum(ll(k), na_d$person)[, 1])))))
ecm_at <- function(m, d = na_d, inits = NULL, ...) {
  cond_ecm(cond_model(m, d, inits = inits), max_iter = 15, tol = 1e-6, ...)
}
val <- \(f) suppressWarnings(as.numeric(logLik(f)))

test_that("a latent variable inside the thresholds of an ordinal response is integrated over", {
  f <- suppressWarnings(ecm_at(jaba.graph::jaba_model({
    k ~ normal(0, 1, dim = c(J, 2))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ partial_credit(0, k[item, ] - theta[person], observed = TRUE)
  })))
  expect_equal(val(f), marginal(\(t, z) pcm_ll(na_d$y, t, f$values$k[na_d$item, ])), tolerance = 1e-6)
  # disc reads theta
  f <- suppressWarnings(ecm_at(jaba.graph::jaba_model({
    k ~ normal(0, 1, dim = c(J, 2))
    h ~ normal(0.3, 0.1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ partial_credit(theta[person], k[item, ], disc = exp(h * theta[person]), observed = TRUE)
  }), n_nodes = 41))
  expect_equal(val(f), marginal(\(t, z) pcm_ll(na_d$y, t, f$values$k[na_d$item, ], exp(f$values$h * t))), tolerance = 1e-4)
})

test_that("a class inside the thresholds or the discrimination is summed over", {
  ini <- list(k = rbind(c(-1, 0.5), c(0, 1)))
  f <- suppressWarnings(ecm_at(jaba.graph::jaba_model({
    w ~ dirichlet(a2)
    k ~ normal(0, 1, dim = c(2, 2))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ partial_credit(0, k[z[person], ], observed = TRUE)
  }), inits = ini))
  v <- f$values
  expect_equal(val(f), class_marginal(\(z) pcm_ll(na_d$y, 0, v$k[rep(z, length(na_d$y)), ]), v$w))
  f <- suppressWarnings(ecm_at(jaba.graph::jaba_model({
    w ~ dirichlet(a2)
    k1 ~ normal(0, 1, dim = 2)
    k2 ~ normal(0, 1, dim = 2)
    a ~ half_normal(1, dim = 2)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ partial_credit(theta[person], (z[person] == 1) * k1 + (z[person] == 2) * k2, disc = a[z[person]], observed = TRUE)
  }), inits = list(k1 = c(-1, 0.5), k2 = c(0, 1)), n_nodes = 31))
  v <- f$values
  K <- rbind(v$k1, v$k2)
  expect_equal(val(f), marginal(\(t, z) pcm_ll(na_d$y, t, K[rep(z, length(na_d$y)), ], v$a[z]), v$w), tolerance = 1e-5)
  f <- suppressWarnings(ecm_at(jaba.graph::jaba_model({
    w ~ dirichlet(a2)
    k ~ normal(0, 1, dim = c(2, 2)) |> ordered()
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ ordered_logistic(0, k[z[person], ], observed = TRUE)
  }), inits = ini))
  v <- f$values
  expect_equal(val(f), class_marginal(\(z) grm_ll(na_d$y, 0, v$k[rep(z, length(na_d$y)), ]), v$w))
})

test_that("a class or a kinked function of theta in categorical logits is integrated correctly", {
  f <- suppressWarnings(ecm_at(jaba.graph::jaba_model({
    w ~ dirichlet(a2)
    lg ~ normal(0, 1, dim = c(J, 2, n_cat))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ categorical(logit = lg[item, z[person], ], observed = TRUE)
  }), inits = list(lg = array(sin(1:30), c(5, 2, 3)))))
  v <- f$values
  n <- length(na_d$y)
  cat_ll <- function(Z) Z[cbind(seq_len(n), na_d$y)] - log(rowSums(exp(Z)))
  expect_equal(val(f), class_marginal(\(z) cat_ll(v$lg[, z, ][na_d$item, ]), v$w))
  # 0, 1, 2 do not show the kink of pmax()
  f <- suppressWarnings(ecm_at(jaba.graph::jaba_model({
    a ~ normal(0, 1, dim = c(J, n_cat))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ categorical(logit = a[item, ] * pmax(theta[person], 0), observed = TRUE)
  }), n_nodes = 101))
  expect_equal(val(f), marginal(\(t, z) cat_ll(f$values$a[na_d$item, ] * max(t, 0)), grid = seq(-8, 8, length.out = 1601)),
    tolerance = 1e-4)
})

test_that("max() and min() with several arguments work row by row over the nodes", {
  bern <- \(eta) stats::dbinom(na_d$x, 1, stats::plogis(eta), log = TRUE)
  f <- suppressWarnings(ecm_at(jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    x ~ bernoulli(logit = max(theta[person] - b[item], -0.5), observed = TRUE)
  }), n_nodes = 101))
  expect_equal(val(f), marginal(\(t, z) bern(pmax(t - f$values$b[na_d$item], -0.5)), grid = seq(-8, 8, length.out = 1601)),
    tolerance = 1e-3)
  # DINO: the class is two attributes
  d <- c(na_d, list(Q = cbind(c(1, 0, 1, 1, 0), c(0, 1, 1, 0, 1))))
  f <- suppressWarnings(ecm_at(jaba.graph::jaba_model({
    pa ~ beta(2, 2, dim = 2)
    al ~ bernoulli(pa, dim = c(N, 2)) |> enumerate()
    d0 ~ normal(-1, 1, dim = J)
    d1 ~ half_normal(2, dim = J)
    x ~ bernoulli(logit = d0[item] + d1[item] * max(al[person, 1] * Q[item, 1], al[person, 2] * Q[item, 2]), observed = TRUE)
  }), d))
  v <- f$values
  P <- expand.grid(0:1, 0:1)
  L <- 0
  for (r in 1:4) {
    on <- pmax(P[r, 1] * d$Q[d$item, 1], P[r, 2] * d$Q[d$item, 2])
    L <- L + prod(stats::dbinom(unlist(P[r, ]), 1, v$pa)) *
      exp(rowsum(bern(v$d0[d$item] + v$d1[d$item] * on), d$person)[, 1])
  }
  expect_equal(val(f), sum(log(L)))
})

test_that("a node matrix is never filled up from one number", {
  cm <- cond_model(jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    x ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  }), na_d)
  k <- which(vapply(cm$ir$decls, `[[`, "", "target") == "x")
  setup <- ecm_setup(cm, cond_plan(cm), "map", 5, FALSE)
  st <- stacked_of(setup)
  ok <- eval_decl_nodes(cm, setup, k, quote(theta[person[i]] - b[item[i]]), cm$values, st)
  one <- eval_decl_nodes(cm, setup, k, quote(range(theta[person[i]])[1]), cm$values, st)
  expect_true(is.null(one) || length(one) == length(ok))
})

test_that("a bound with one value per element, also when it reads a parameter, does not recurse", {
  d <- c(na_d, list(lo = c(-3, -4, -3, -4, -3)))
  cm <- cond_model(jaba.graph::jaba_model({
    b ~ normal(0, 2, lower = lo, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    x ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  }), d)
  f <- cond_ecm(cm)
  expect_equal(val(f), marginal(\(t, z) stats::dbinom(na_d$x, 1, stats::plogis(t - f$values$b[na_d$item]), log = TRUE)),
    tolerance = 1e-6)
  expect_true(all(f$values$b > d$lo))
  set.seed(1)
  g <- cond_gibbs(cm, n_iter = 200)
  expect_true(all(is.finite(g$draws)))
  cm <- cond_model(jaba.graph::jaba_model({
    s ~ half_normal(1)
    b ~ normal(0, 2, lower = s * lo, dim = J)
    theta ~ normal(0, 1, dim = N)
    x ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  }), d)
  g <- cond_gibbs(cm, n_iter = 200)
  B <- g$draws[, sprintf("b[%d]", 1:5)]
  expect_true(all(B > outer(g$draws[, "s"], d$lo)))
})

test_that("a latent matrix stops with how to write it, and that way of writing works", {
  d <- c(na_d, list(ts = c(1, 1, 2, 2, 2)))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = J)
    th ~ normal(0, 1, dim = c(N, 2)) |> quadrature()
    x ~ bernoulli(logit = th[person, 1] + 0.5 * th[person, 2] - b[item], observed = TRUE)
  })
  expect_error(cond_ecm(cond_model(m, d)), "write each column as its own variable, like th1 ~ normal")
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = J)
    th ~ normal(0, 1, dim = N) |> quadrature()
    s ~ half_normal(1)
    g ~ normal(0, s, dim = c(N, 2)) |> quadrature()
    x ~ bernoulli(logit = th[person] + g[person, ts[item]] - b[item], observed = TRUE)
  })
  expect_error(cond_ecm(cond_model(m, d)), "`th` has 30 and `g` has 60. `g` is a matrix.*k\\[item\\] == 1\\) \\* g1\\[person\\]")
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = J)
    th ~ normal(0, 1, dim = N) |> quadrature()
    g1 ~ normal(0, 0.5, dim = N) |> quadrature()
    g2 ~ normal(0, 0.5, dim = N) |> quadrature()
    x ~ bernoulli(logit = th[person] + (ts[item] == 1) * g1[person] + (ts[item] == 2) * g2[person] - b[item], observed = TRUE)
  })
  expect_true(cond_ecm(cond_model(m, d), n_nodes = 9)$converged)
})

test_that("a declaration that reads only some integrated variables is computed at the nodes that differ for it", {
  d <- c(na_d, list(Q = cbind(c(1, 0, 1, 1, 0), c(0, 1, 1, 0, 1))))
  cm <- cond_model(jaba.graph::jaba_model({
    s ~ half_normal(2, dim = 2)
    d0 ~ normal(-1, 1, dim = J)
    d1 ~ half_normal(2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    al ~ bernoulli(logit = s * theta, dim = c(N, 2)) |> enumerate()
    x ~ bernoulli(logit = d0[item] + d1[item] * al[person, 1]^Q[item, 1] * al[person, 2]^Q[item, 2], observed = TRUE)
  }), d)
  setup <- ecm_setup(cm, cond_plan(cm), "map", 5, FALSE)
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- cm$values
  st <- stacked_of(setup)
  for (k in which(vapply(cm$ir$decls, `[[`, "", "target") %in% c("x", "al"))) {
    few <- nodes_of_decl(cm, setup, k, st)
    if (cm$ir$decls[[k]]$target == "x") expect_equal(nrow(few$setup$nodes), 4) else expect_null(few)
    expect_equal(decl_loglik_nodes(cm, setup, k, cm$values, st), decl_loglik_nodes_at(cm, setup, k, cm$values, st))
  }
})
