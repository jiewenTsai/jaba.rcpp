test_that("ECM for the 2PL (ML) is monotone and reaches the optim maximum", {
  cm <- cond_model(model_2pl, sim_2pl(N = 300, J = 5, seed = 5))
  fit <- cond_ecm(cm, prior = "ml", n_nodes = 21, tol = 1e-9)
  chk <- cond_check_ecm(fit)
  expect_true(fit$converged)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-2)
  expect_lt(chk$optim_gain, 1e-6)
  expect_lt(chk$optim_diff, 1e-3)
})

test_that("SQUAREM reaches the plain ECM solution in fewer ECM steps, and stays monotone", {
  cm <- cond_model(model_2pl, sim_2pl(N = 300, J = 5, seed = 5))
  plain <- cond_ecm(cm, prior = "ml", tol = 1e-10, max_iter = 3000, accelerate = FALSE, adaptive = FALSE)
  fast <- cond_ecm(cm, prior = "ml", tol = 1e-10, max_iter = 3000, accelerate = TRUE, adaptive = FALSE)
  expect_true(plain$converged)
  expect_true(fast$converged)
  expect_gt(min(diff(fast$objective)), -1e-8)
  expect_equal(utils::tail(fast$objective, 1), utils::tail(plain$objective, 1), tolerance = 1e-7)
  expect_equal(fast$values$a, plain$values$a, tolerance = 1e-3)
  expect_equal(fast$values$b, plain$values$b, tolerance = 1e-3)
  expect_lt(fast$n_steps, plain$n_steps / 2)
  expect_gt(fast$n_accepted, 0)
})

test_that("SQUAREM with an MH block and a truncated support stays in the support", {
  cm <- cond_model(model_probit_ln, sim_2pl(N = 100, J = 4))
  fit <- cond_ecm(cm, prior = "map", tol = 1e-8, max_iter = 300, accelerate = TRUE)
  expect_gt(min(diff(fit$objective)), -1e-8)
  expect_true(all(fit$values$a > 0))
})

test_that("ECM with an MH block (lognormal a, probit) is monotone", {
  cm <- cond_model(model_probit_ln, sim_2pl(N = 100, J = 4))
  fit <- cond_ecm(cm, prior = "map", tol = 1e-8, max_iter = 300)
  expect_gt(min(diff(fit$objective)), -1e-8)
})

test_that("2PL ML matches birtRcpp::ecm()", {
  d <- sim_2pl(N = 300, J = 5, seed = 5)
  fit <- cond_ecm(cond_model(model_2pl, d), prior = "ml", n_nodes = 41, tol = 1e-11, max_iter = 3000)
  ref <- birt_ref("ecm")$sim_2pl
  expect_equal(utils::tail(fit$objective, 1), ref$logLik, tolerance = 1e-6)
  expect_close(c(fit$values$a, fit$values$b), unlist(ref$values), 1e-3)
})

test_that("ECM with gamma precision blocks (ML) reaches the optim maximum", {
  cm <- cond_model(model_prec_q, sim_2pl(N = 300, J = 5, seed = 5))
  fit <- cond_ecm(cm, prior = "ml", tol = 1e-10)
  chk <- cond_check_ecm(fit)
  expect_true(fit$converged)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-2)
  expect_lt(chk$optim_gain, 1e-6)
  expect_lt(chk$optim_diff, 1e-3)
})

test_that("ECM with a hierarchical precision (MAP, no quadrature) is monotone", {
  cm <- cond_model(model_prec, sim_2pl(N = 60, J = 5))
  fit <- cond_ecm(cm, prior = "map", tol = 1e-8, max_iter = 500)
  expect_gt(min(diff(fit$objective)), -1e-8)
  expect_true(all(fit$values$tau > 0) && fit$values$phi > 0)
  expect_gt(fit$iterations, 2)
})

test_that("ECM leaves a saddle point: NRM slopes that start at 0", {
  # When all slopes start at 0 the sign is symmetric. Every ECM step keeps the symmetry, so it stops at the saddle point
  # with slopes of 0 and still reports convergence
  d <- sim_poly(N = 400, J = 3, K = 3, type = "gpcm")
  d$zero <- matrix(c(0, NA, NA), 3, 3, byrow = TRUE)
  cm <- cond_model(model_nrm, d)
  # The default starting values are not 0; to start at the saddle point they must be given
  zero <- cm$values
  expect_true(all(cond_start(cm)$sl[2:3, ] != 0) || all(cond_start(cm)$sl[, 2:3] != 0))
  stuck <- cond_ecm(cm, saddle = FALSE, init = zero)
  expect_true(stuck$converged)
  expect_lt(max(abs(stuck$values$sl)), 1e-6)
  expect_null(stuck$left_saddle)
  fit <- cond_ecm(cm, init = zero)
  expect_equal(fit$left_saddle, 1L)
  expect_true(fit$converged)
  expect_gt(tail(fit$objective, 1), tail(stuck$objective, 1) + 10)
  # The two mirrored modes are equally high, and the one with positive slopes is taken: the ability estimates go in the same
  # direction as the total score
  expect_true(all(as.numeric(fit$values$sl)[4:9] > 0.3))
  expect_gt(cor(as.numeric(fit$eap), as.numeric(tapply(d$y, d$person, sum))), 0.9)
  # The new solution is a mode: checking again finds no direction that bends upwards
  expect_null(ecm_downhill(fit)$downhill)
  # The same for ML
  ml <- cond_ecm(cm, prior = "ml", init = zero)
  expect_equal(ml$left_saddle, 1L)
  expect_true(all(as.numeric(ml$values$sl)[4:9] > 0.3))
  # A run that starts near the mirrored mode stays at that mode (it is not a saddle point)
  init <- fit$values
  init$sl <- -init$sl
  mirror <- cond_ecm(cm, init = init)
  expect_equal(mirror$left_saddle, 0L)
  expect_true(all(as.numeric(mirror$values$sl)[4:9] < -0.3))
  expect_equal(tail(mirror$objective, 1), tail(fit$objective, 1), tolerance = 1e-6)
})

test_that("the saddle check leaves other fits alone", {
  cm <- cond_model(model_2pl, sim_2pl(N = 400, J = 8))
  off <- cond_ecm(cm, saddle = FALSE)
  on <- cond_ecm(cm)
  expect_equal(on$left_saddle, 0L)
  expect_identical(on$values, off$values)
  expect_identical(on$objective, off$objective)
  # No check when a parameter stops at a bound (a reverse-scored item, whose slope is at its lower bound 0)
  d <- sim_2pl(N = 300, J = 6, seed = 3)
  d$y[d$item == 1] <- 1L - d$y[d$item == 1]
  bound <- cond_ecm(cond_model(model_2pl, d))
  expect_equal(bound$left_saddle, 0L)
  expect_lt(bound$values$a[1], 1e-8)
})

test_that("ECM leaves the saddle of a higher-order DINA model (higher-order slopes that start at 0)", {
  cm <- cond_model(model_hodina, sim_hodina())
  stuck <- cond_ecm(cm, saddle = FALSE, init = cm$values)
  expect_lt(max(abs(stuck$values$lam)), 1e-6)
  fit <- cond_ecm(cm, init = cm$values)
  expect_equal(fit$left_saddle, 1L)
  expect_true(all(fit$values$lam > 0.5))
  expect_gt(tail(fit$objective, 1), tail(stuck$objective, 1) + 10)
  # The default starting values are not at the saddle point, and the result is the same
  expect_equal(tail(cond_ecm(cm)$objective, 1), tail(fit$objective, 1), tolerance = 1e-6)
})

test_that("a slope that runs away between two nodes is not a solution", {
  set.seed(5042)
  z <- rnorm(200)
  th <- 0.5 * z + rnorm(200)
  p1 <- expand.grid(person = 1:200, item = 1:4)
  p2 <- expand.grid(person = 1:200, item = 1:3)
  p1 <- p1[runif(nrow(p1)) > 0.15, ]
  p2 <- p2[runif(nrow(p2)) > 0.15, ]
  k <- rbind(c(-1, 0.5), c(-0.5, 1), c(0, 1.3))
  y <- rbinom(nrow(p1), 1, plogis(c(1, 0.7, 1.4, 1.1)[p1$item] * (th[p1$person] - c(-1, 0, 0.5, 1)[p1$item])))
  u <- rlogis(nrow(p2)) + c(1, 1.5, 0.8)[p2$item] * th[p2$person]
  d <- list(N = 200, J = 4, G = 3, z = z, person = p1$person, item = p1$item, y = y, pg = p2$person, ig = p2$item,
    w = 1 + (u > k[cbind(p2$item, 1)]) + (u > k[cbind(p2$item, 2)]))
  m <- jaba.graph::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 3, dim = J)
    al ~ normal(1, 1, dim = G, lower = 0)
    k ~ normal(0, 3, dim = c(G, 2)) |> ordered()
    g ~ normal(0, 1)
    theta ~ normal(g * z, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
    w ~ ordered_logistic(eta = al[ig] * theta[pg], cutpoints = k[ig, ], observed = TRUE)
  })
  fit <- NULL
  w <- capture_warnings(fit <- cond_ecm(cond_model(m, d), prior = "ml"))
  if (abs(fit$grid_gap) > 1) {
    expect_false(fit$converged)
    expect_match(w, "a\\[3\\] goes to infinity.*bounds = list\\(a = c\\(0, 20\\)\\)", all = FALSE)
    expect_warning(logLik(fit), "log-likelihood is not accurate")
  } else expect_equal(as.numeric(logLik(fit)), -898.123, tolerance = 1e-4)
  inside <- cond_ecm(cond_model(m, d), prior = "ml", bounds = list(a = c(0, 50)))
  expect_equal(as.numeric(logLik(inside)), -898.123, tolerance = 1e-5)
})

test_that("few persons that differ little: no crash, and a message that names a prior", {
  set.seed(15003)
  N <- 15
  p <- expand.grid(person = 1:N, item = 1:5)
  th <- rnorm(N)
  ze <- 0.3 * th + rnorm(N, 0, 0.3)
  y <- rbinom(nrow(p), 1, plogis(th[p$person] - seq(-1, 1, length.out = 5)[p$item]))
  d <- list(N = N, J = 5, person = p$person, item = p$item, y = y, person_t = p$person, item_t = p$item,
    lt = 3 - ze[p$person] + rnorm(nrow(p), 0, 0.4))
  w <- capture_warnings(fit <- cond_ecm(cond_model(rt_example("cross"), d)))
  expect_false(fit$converged)
  expect_match(w, "a prior that is 0 at 0, for example .* ~ inv_gamma\\(2, 1\\)", all = FALSE)
  expect_false(any(grepl("prior = \"map\"", w)))
  proper <- rt_example("cross") |> with_line(quote(v ~ inv_gamma(2, 0.1))) |> with_line(quote(sigma2 ~ inv_gamma(2, 0.1, dim = J)))
  good <- cond_ecm(cond_model(proper, d))
  expect_true(good$converged)
  expect_gt(good$values$v, 0.01)
})

test_that("what is given in the wrong place stops with what to write", {
  cm <- cond_model(model_2pl, sim_2pl())
  expect_error(cond_ecm(model_2pl), "from cond_model\\(\\).*cm <- cond_model\\(model, data\\)")
  expect_error(cond_ecm(cm, "ml"), "second argument.*prior = \"ml\"")
  expect_error(cond_gibbs(cm, 100), "second argument.*n_iter = ")
})

test_that("ECM moves when a probability reaches 0 or 1 at some nodes", {
  # The complementary log-log link written as an ordinary expression: at nodes of very high ability 1 - p is numerically 0,
  # and the log-likelihood is -Inf. The weight 0 of these nodes times -Inf used to become NaN; the CM step did not move, and
  # yet it reported convergence
  set.seed(1)
  N <- 300
  J <- 5
  b0 <- seq(-1, 1, length.out = J)
  d <- list(N = N, J = J, person = rep(seq_len(N), J), item = rep(seq_len(J), each = N))
  d$y <- stats::rbinom(N * J, 1, 1 - exp(-exp(stats::rnorm(N)[d$person] - b0[d$item])))
  model <- jaba.graph::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(1 - exp(-exp(theta[person] - b[item])), observed = TRUE)
  })
  cm <- cond_model(model, d)
  fit <- cond_ecm(cm, prior = "ml")
  # The path without merging and without acceleration must reach the same solution
  plain <- cond_ecm(cm, prior = "ml", collapse = FALSE, accelerate = FALSE)
  expect_lt(max(abs(fit$values$b - plain$values$b)), 1e-3)
  expect_true(fit$converged)
  expect_gt(fit$iterations, 3)
  expect_lt(max(abs(fit$values$b - b0)), 0.4)
  expect_lt(cond_check_ecm(fit)$gradient, 1e-2)
})
