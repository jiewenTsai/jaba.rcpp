# Standard methods of the result objects (R/methods.R)

test_that("an ML fit gives logLik, df, nobs, AIC and BIC", {
  d <- sim_2pl(N = 80, J = 5, seed = 3)
  cm <- cond_model(model_2pl, d)
  fit <- cond_ecm(cm, prior = "ml")
  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(as.numeric(ll), utils::tail(fit$objective, 1))
  expect_identical(attr(ll, "df"), 10L)
  expect_identical(nobs(fit), 80L)
  expect_equal(AIC(fit), -2 * as.numeric(ll) + 2 * 10)
  expect_equal(BIC(fit), -2 * as.numeric(ll) + log(80) * 10)
  expect_named(coef(fit), c(sprintf("a[%d]", 1:5), sprintf("b[%d]", 1:5)))
  expect_equal(unname(coef(fit)), c(fit$values$a, fit$values$b))
})

test_that("vcov, confint and summary agree with cond_se", {
  d <- sim_2pl(N = 80, J = 5, seed = 3)
  fit <- cond_ecm(cond_model(model_2pl, d), prior = "ml")
  se <- cond_se(fit)
  expect_equal(vcov(fit), se$vcov)
  s <- summary(fit)
  expect_named(s, c("par", "estimate", "sd", "lower", "upper", "z", "p"))
  expect_identical(names(s)[1:5], c("par", "estimate", "sd", "lower", "upper"))
  expect_equal(s$estimate, unname(coef(fit)))
  expect_equal(s$sd, unname(se$se_vector))
  ci <- confint(fit, level = 0.9, scale = "natural")
  expect_equal(unname(ci[, 2] - ci[, 1]), unname(2 * stats::qnorm(0.95) * se$se_vector))
  expect_equal(unname(confint(fit, "b[2]")[1, ]), c(s$lower[7], s$upper[7]))
  expect_true(all(is.na(summary(fit, se = FALSE)$sd)))
  # a is positive: its interval is on the log scale, and there is no test of "equal to 0"
  a <- fit$values$a
  q <- stats::qnorm(0.975) * se$se$a / a
  expect_equal(unname(confint(fit, "a")), unname(cbind(a * exp(-q), a * exp(q))), tolerance = 1e-10)
  expect_true(all(is.na(s$z[1:5])))
  expect_equal(s$z[6:10], unname(se$estimate / se$se_vector)[6:10])
  expect_equal(s$p[6:10], 2 * stats::pnorm(-abs(s$z[6:10])))
  expect_equal(summary(fit, pars = c("b", "a[2]"))$par, c(sprintf("b[%d]", 1:5), "a[2]"))
  expect_equal(summary(fit, pars = "b", method = "xpd")$sd, unname(cond_se(fit, "xpd")$se$b))
  expect_error(summary(fit, pars = "bb"), "no parameter is called `bb`. Did you mean `b`")
  expect_error(confint(fit, 20), "1 to 10")
  expect_error(confint(fit, level = 95), "between 0 and 1")
  expect_output(print(s), "Maximum likelihood, 95% intervals")
})

test_that("intervals of probabilities and covariance matrices stay inside their range", {
  lims <- cbind(c(0, 0, -Inf, -1, -Inf), c(1, Inf, Inf, 1, 2))
  x <- c(0.02, 0.1, 0.5, 0.95, 1.9)
  se <- c(0.03, 0.2, 0.4, 0.1, 0.3)
  ci <- wald_interval(x, se, lims)
  expect_true(all(ci[, 1] > lims[, 1] & ci[, 2] < lims[, 2] & ci[, 1] < x & x < ci[, 2]))
  z <- stats::qnorm(0.975)
  expect_equal(ci[1, ], stats::plogis(stats::qlogis(0.02) + c(-1, 1) * z * 0.03 / (0.02 * 0.98)))
  expect_equal(ci[4, ], tanh(atanh(0.95) + c(-1, 1) * z * 0.1 / (1 - 0.95^2)))
  expect_equal(ci[3, ], 0.5 + c(-1, 1) * z * 0.4)
  expect_equal(ci[5, ], 2 - 0.1 * exp(c(1, -1) * z * 3))
  fit <- suppressWarnings(cond_ecm(cond_model(model_cfa_q, c(sim_cfa(N = 100), list(mk = rep(c(1, 0, 0), 2)))), n_nodes = 5))
  l <- element_limits(fit)
  expect_equal(l[grepl("^Phi", names(coef(fit))), 1], c(0, -Inf, -Inf, 0))
})

test_that("at a posterior mode logLik is the likelihood part, and AIC and BIC use it", {
  d <- sim_2pl(N = 80, J = 5, seed = 3)
  cm <- cond_model(model_2pl, d)
  fit <- cond_ecm(cm, prior = "map", adaptive = FALSE)
  ll <- logLik(fit)
  ref <- ecm_objective(cm, ecm_setup(cm, fit$plan, "ml", NULL), fit$values)$value
  expect_equal(as.numeric(ll), ref, tolerance = 1e-10)
  expect_gt(as.numeric(ll), utils::tail(fit$objective, 1))
  expect_equal(attr(ll, "df"), 10)
  expect_equal(AIC(fit), -2 * as.numeric(ll) + 20)
  expect_equal(BIC(fit), -2 * as.numeric(ll) + 10 * log(80))
  # The mode is not the maximum of the likelihood
  expect_lt(as.numeric(ll), as.numeric(logLik(cond_ecm(cm, prior = "ml"))))
})

test_that("Gibbs draws carry a class and stay a list", {
  d <- sim_2pl(N = 40, J = 4, seed = 5)
  cm <- cond_model(model_2pl, d)
  set.seed(11)
  g <- cond_gibbs(cm, n_iter = 300, n_burn = 100, monitor = c("a", "b"))
  expect_s3_class(g, "jaba_cond_gibbs")
  expect_true(is.list(g))
  s <- summary(g)
  expect_named(s, c("par", "estimate", "sd", "lower", "upper", "median", "ess_bulk", "ess_tail", "rhat"))
  expect_identical(s$par, colnames(g$draws))
  expect_equal(s$estimate, unname(colMeans(g$draws)))
  # The first five columns are those of every engine; the interval is that of confint(), `level` included
  expect_identical(names(s)[1:5], c("par", "estimate", "sd", "lower", "upper"))
  expect_equal(unname(as.matrix(as.data.frame(s)[c("lower", "upper")])), unname(confint(g)))
  expect_equal(s$median, unname(apply(g$draws, 2, stats::median)))
  expect_equal(summary(g, level = 0.5)$upper, unname(confint(g, level = 0.5)[, 2]))
  expect_error(summary(g, probs = c(0.1, 0.9)), "no `probs` any more. Write `level = 0.9`")
  expect_output(print(s), "Posterior mean, 95% intervals")
  expect_equal(coef(g), colMeans(g$draws))
  expect_equal(vcov(g), stats::cov(g$draws))
  expect_identical(as.matrix(g), g$draws)
  expect_true(all(s$ess_bulk > 0 & s$ess_bulk <= 300 * log10(300)))
  expect_output(print(g), "300 kept draws of 8 monitored elements, 1 chain")
})

test_that("ecm() leaves the symmetric point of a mixture, and reports it when it is the end", {
  set.seed(3)
  N <- 150
  J <- 6
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  z <- stats::rbinom(N, 1, 0.5) + 1
  p_true <- rbind(rep(0.2, J), rep(0.8, J))
  y <- stats::rbinom(N * J, 1, p_true[cbind(z[person], item)])
  lca <- jaba.graph::jaba_model({
    p ~ beta(ab, ab, dim = c(2, J))
    w ~ dirichlet(c(1, 1))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p[z[person], item]) |> manifest()
  })
  d <- list(y = y, person = person, item = item, N = N, J = J, ab = 1)
  cm <- cond_model(lca, d)
  # Two classes with the same starting values
  expect_no_warning(fit <- cond_ecm(cm, prior = "ml", init = cm$values))
  expect_true(fit$converged)
  # A prior that holds every p at 0.5 and answers without classes: nothing higher is near
  d$ab <- 200
  d$y <- stats::rbinom(N * J, 1, 0.5)
  same <- cond_model(lca, d)
  expect_warning(none <- cond_ecm(same, prior = "map", init = same$values), "classes are identical")
  expect_true(none$identical_classes)
  expect_false(none$converged)
  expect_output(print(none), "The classes are identical")
  init <- cm$values
  init$p <- rbind(rep(0.3, J), rep(0.7, J))
  expect_no_warning(fit2 <- cond_ecm(cm, prior = "ml", init = init))
  expect_false(fit2$identical_classes)
  expect_equal(utils::tail(fit2$objective, 1), utils::tail(fit$objective, 1), tolerance = 1e-6)
  expect_equal(sort(rowMeans(fit2$values$p)), c(0.2, 0.8), tolerance = 0.1)
  # The default starting values spread the classes out
  expect_no_warning(own <- cond_ecm(cm, prior = "ml"))
  expect_equal(utils::tail(own$objective, 1), utils::tail(fit2$objective, 1), tolerance = 1e-6)
})

test_that("printing a model shows its variables, not the data", {
  cm <- cond_model(model_2pl, sim_2pl(N = 20, J = 3)[c("y", "person", "item", "N", "J")])
  out <- utils::capture.output(print(cm))
  expect_match(out[1], "jaba model: [0-9]+ unknown variables")
  expect_true(any(grepl("theta: 20", out)))
  expect_lt(length(out), 25)
})

test_that("some classes that coincide are named, except when they are equal by design", {
  set.seed(1)
  N <- 300
  J <- 6
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  p_true <- rbind(rep(0.15, J), rep(c(0.85, 0.2), each = 3), rep(0.85, J))
  z <- sample(3, N, TRUE)
  y <- stats::rbinom(N * J, 1, p_true[cbind(z[person], item)])
  lca <- jaba.graph::jaba_model({
    p ~ beta(1, 1, dim = c(3, J))
    w ~ dirichlet(c(1, 1, 1))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p[z[person], item]) |> manifest()
  })
  cm <- cond_model(lca, list(y = y, person = person, item = item, N = N, J = J))
  init <- cm$values
  init$p <- rbind(rep(0.3, J), rep(0.3, J), rep(0.7, J))
  expect_warning(fit <- cond_ecm(cm, prior = "ml", init = init, saddle = FALSE), "classes 1 and 2 have the same parameters")
  expect_equal(fit$same_classes, list(1:2))
  expect_false(fit$identical_classes)
  expect_output(print(fit), "Classes 1 and 2 have the same parameters")
  # With the check it leaves the point where two classes are the same
  expect_gt(utils::tail(cond_ecm(cm, prior = "ml", init = init)$objective, 1), utils::tail(fit$objective, 1) + 10)
  init$p <- rbind(rep(0.2, J), rep(c(0.7, 0.3), each = 3), rep(0.8, J))
  expect_no_warning(fit3 <- cond_ecm(cm, prior = "ml", init = init))
  expect_length(fit3$same_classes, 0)
  expect_gt(utils::tail(fit3$objective, 1), utils::tail(fit$objective, 1) + 10)

  # classes 1 and 3, and 2 and 4, use the same item probabilities by construction
  tied <- jaba.graph::jaba_model({
    p ~ beta(1, 1, dim = c(2, J))
    w ~ dirichlet(c(1, 1, 1, 1))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p[prof[z[person]], item]) |> manifest()
  })
  cm <- cond_model(tied, list(y = y, person = person, item = item, N = N, J = J, prof = c(1, 2, 1, 2)))
  init <- cm$values
  init$p <- rbind(rep(0.3, J), rep(0.7, J))
  fit4 <- cond_ecm(cm, prior = "ml", init = init)
  expect_length(same_class_groups(fit4$posterior), 2)
  expect_length(fit4$same_classes, 0)
})

test_that("several chains: R-hat compares the chains", {
  set.seed(8)
  n <- 2000
  ar <- function(shift = 0) as.numeric(stats::arima.sim(list(ar = 0.5), n)) + shift
  same <- c(ar(), ar(), ar())
  apart <- c(ar(), ar(), ar(3))
  chain <- rep(1:3, each = n)
  rhat <- \(x, chain = NULL) draws_diagnostics(cbind(x = x), chain)$rhat
  expect_lt(rhat(same, chain), 1.01)
  # Each chain is stationary by itself, so the split R-hat does not show it; only a comparison across chains does
  expect_lt(max(vapply(split(apart, chain), rhat, numeric(1))), 1.01)
  expect_gt(rhat(apart, chain), 1.5)
})

test_that("cond_gibbs(chains = ) stacks the chains and is reproducible", {
  d <- sim_2pl(N = 120, J = 5)
  cm <- cond_model(model_2pl, d)
  set.seed(4)
  g <- cond_gibbs(cm, n_iter = 150, n_burn = 100, monitor = c("a", "b"), chains = 3)
  expect_s3_class(g, "jaba_cond_gibbs")
  expect_equal(nrow(g$draws), 450)
  expect_equal(g$chain, rep(1:3, each = 150))
  expect_equal(g$n_chains, 3)
  # The three chains use different random numbers
  expect_gt(max(abs(g$draws[1:150, ] - g$draws[151:300, ])), 1e-3)
  s <- summary(g)
  expect_equal(attr(s, "n_chains"), 3)
  expect_true(all(is.finite(s$rhat)) && all(s$rhat < 1.3))
  expect_equal(s$rhat[1], posterior::rhat(matrix(g$draws[, 1], ncol = 3)))
  expect_output(print(g), "3 chains")
  set.seed(4)
  g2 <- cond_gibbs(cm, n_iter = 150, n_burn = 100, monitor = c("a", "b"), chains = 3)
  expect_identical(g$draws, g2$draws)
  # With the same starting values, the first chain equals a run with only one chain (by default the chains start at
  # different points)
  set.seed(4)
  one <- cond_gibbs(cm, n_iter = 150, n_burn = 100, monitor = c("a", "b"))
  set.seed(4)
  same <- cond_gibbs(cm, n_iter = 150, n_burn = 100, monitor = c("a", "b"), chains = 2, init = cm$values)
  expect_identical(one$draws, same$draws[1:150, , drop = FALSE])
  expect_null(one$chain)
  # Each chain with its own starting values
  inits <- list(cm$values, cm$values)
  inits[[2]]$b <- inits[[2]]$b + 1
  set.seed(5)
  g3 <- cond_gibbs(cm, n_iter = 50, n_burn = 50, monitor = "b", init = inits, chains = 2)
  expect_equal(nrow(g3$draws), 100)
  expect_error(cond_gibbs(cm, n_iter = 5, n_burn = 5, init = inits, chains = 3), "2 sets of starting values")
  expect_error(cond_gibbs(cm, n_iter = 5, n_burn = 5, chains = 0), "whole number")
})

test_that("nobs() counts the rows when nothing is integrated out, and BIC() equals that of lm()", {
  set.seed(7)
  x <- rnorm(25)
  y <- 1 - 0.4 * x + rnorm(25)
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 10)
    b ~ normal(0, 10)
    s ~ half_normal(5)
    y ~ normal(a + b * x, s) |> manifest()
  })
  e <- cond_ecm(cond_model(m, list(x = x, y = y)), prior = "ml")
  expect_equal(nobs(e), 25)
  expect_equal(BIC(e), BIC(lm(y ~ x)), tolerance = 1e-6)
})

test_that("df with prior = \"ml\" counts the parameters that the likelihood reads", {
  d <- sim_2pl(N = 60, J = 5)
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 2)
    sb ~ half_normal(2)
    b ~ normal(mu, sb, dim = J)
    s ~ half_normal(2)
    theta ~ normal(0, s, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  # Free are b[1:5] and the standard deviation of theta; mu and sb are only in the prior of b
  e <- cond_ecm(cond_model(m, d), prior = "ml")
  expect_equal(attr(logLik(e), "df"), 6)
  # Items without data do not count
  d$J <- 7
  e <- cond_ecm(suppressMessages(cond_model(m, d)), prior = "ml")
  expect_equal(attr(logLik(e), "df"), 6)
  # All elements read through a class index count: p is 5 x 2, w is one free proportion
  lca <- jaba.graph::jaba_model({
    w ~ dirichlet(c(1, 1))
    p ~ beta(1, 1, dim = c(J, 2))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p = p[item, z[person]]) |> manifest()
  })
  d$J <- 5
  set.seed(1)
  cm <- cond_model(lca, d, inits = list(p = cbind(rep(0.3, 5), rep(0.7, 5))))
  e <- suppressWarnings(cond_ecm(cm, prior = "ml"))
  expect_equal(attr(suppressWarnings(logLik(e)), "df"), 11 - sum(e$values$p == 0 | e$values$p == 1))
})

test_that("ecm() shows progress after the wait only, and the fit is the same", {
  set.seed(1)
  g <- jaba.graph::jaba_graph(jaba.graph::jaba_model({
    mu ~ normal(0, 1)
    u ~ normal(0, 1, dim = N) |> latent()
    y ~ normal(mu + u[i], 1) |> manifest()
  }), list(y = rnorm(40), i = 1:40, N = 40))
  said <- function(expr) paste(utils::capture.output(expr, type = "message"), collapse = "\n")
  old <- options(jaba.rcpp.progress_after = NULL)
  on.exit(options(old))
  if (!interactive()) expect_no_match(said(f0 <- jaba.graph::fit(g, ecm())), "iterations")
  options(jaba.rcpp.progress_after = 0)
  expect_match(said(f1 <- jaba.graph::fit(g, ecm())), "ecm(): 0 s, 1 iterations, objective -", fixed = TRUE)
  options(jaba.rcpp.progress_after = Inf)
  expect_no_match(said(f2 <- jaba.graph::fit(g, ecm())), "iterations")
  expect_identical(coef(f1), coef(f2))
  expect_null(ecm_clock$tell)
})
