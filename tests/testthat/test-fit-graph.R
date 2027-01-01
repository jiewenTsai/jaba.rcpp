fg_data <- function(N = 80, J = 4) {
  set.seed(1)
  d <- c(list(N = N, J = J), as.list(expand.grid(person = seq_len(N), item = seq_len(J))))
  d$y <- rbinom(N * J, 1, plogis(rnorm(N)[d$person] - seq(-1, 1, length.out = J)[d$item]))
  d
}
fg_rasch <- jaba.graph::jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

test_that("fit(graph, ecm()) gives the numbers of cond_ecm()", {
  d <- fg_data()
  g <- jaba.graph::jaba_graph(fg_rasch, d)
  m <- jaba.graph::integrate_out(g, theta)
  cm <- cond_model(jaba.graph::dsl_set_inference(fg_rasch, theta = "quadrature"), d)
  expect_identical(jaba.graph::fit(m, ecm())$values, cond_ecm(cm)$values)
  expect_identical(jaba.graph::fit(m, ecm("ml", jaba.graph::quadrature(41)))$values, cond_ecm(cm, prior = "ml", n_nodes = 41)$values)
  expect_identical(jaba.graph::fit(m, ecm(integral = jaba.graph::grid(61)))$values, cond_ecm(cm, adaptive = FALSE, n_nodes = 61)$values)
  s <- list(b = rep(.1, 4))
  start <- cm$values
  start$b[] <- .1
  expect_identical(jaba.graph::fit(m, ecm(init = s))$values, cond_ecm(cm, init = start)$values)
  expect_error(jaba.graph::fit(m, ecm(init = list(bb = 1))), "`init` names `bb`", fixed = TRUE)
  expect_error(jaba.graph::fit(m, ecm(init = list(b = 1))), "must have 4 values", fixed = TRUE)
  expect_error(ecm(control = list(n_nodes = 5)), "`control` has no setting `n_nodes`", fixed = TRUE)
  expect_error(gibbs(control = list(rng = "r")), "`control` has no setting `rng`", fixed = TRUE)
  expect_error(jaba.graph::fit(g, ecm()), "Run: fit(g |> integrate_out(theta), ecm())", fixed = TRUE)
})

test_that("fit(graph, gibbs()) gives the draws of cond_gibbs()", {
  d <- fg_data()
  g <- jaba.graph::jaba_graph(fg_rasch, d)
  run <- function(e) {
    set.seed(5)
    e
  }
  expect_identical(run(jaba.graph::fit(g, gibbs(draws = 60, warmup = 20, chains = 1)))$draws,
    run(cond_gibbs(cond_model(fg_rasch, d), n_iter = 60, n_burn = 20, chains = 1))$draws)
  marked <- cond_model(jaba.graph::dsl_set_inference(fg_rasch, theta = "quadrature"), d)
  expect_message(out <- run(jaba.graph::fit(jaba.graph::integrate_out(g, theta), gibbs(draws = 60, warmup = 20, chains = 1))),
    "gibbs() draws `theta` together with the other variables", fixed = TRUE)
  expect_identical(out$draws, run(cond_gibbs(marked, n_iter = 60, n_burn = 20, chains = 1))$draws)
  expect_error(gibbs(integral = jaba.graph::quadrature(21)), "gibbs() has no `integral`", fixed = TRUE)
  plain <- cond_model(fg_rasch, d)
  expect_identical(run(jaba.graph::fit(jaba.graph::cut_from(g, theta, y), gibbs(draws = 60, warmup = 20, chains = 1)))$draws,
    run(cond_gibbs(plain, plan = cond_plan(plain, cut = list(theta = "y")), n_iter = 60, n_burn = 20, chains = 1))$draws)
  expect_error(gibbs(objective = "ml"), "gibbs() has no `objective`", fixed = TRUE)
})

test_that("fit() says when all persons share one grid, and its messages use the names of fit()", {
  set.seed(1)
  d <- c(list(N = 60, J = 3, al = c(1, 1), t = rnorm(180), y = rbinom(180, 1, .5)), as.list(expand.grid(person = 1:60, item = 1:3)))
  both <- jaba.graph::jaba_model({
    p ~ dirichlet(al)
    b ~ normal(0, 1, dim = c(J, 2))
    z ~ categorical(p, dim = N)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item, z[person]], observed = TRUE)
  })
  start <- list(b = cbind(rep(-1, 3), rep(1, 3)))
  g <- jaba.graph::jaba_graph(both, d) |> jaba.graph::integrate_out(z, theta)
  expect_message(suppressWarnings(jaba.graph::fit(g, ecm(init = start, max_iter = 3))), "discrete and continuous variables are summed out together", fixed = TRUE)
  expect_error(in_new_words(stop("Use cond_gibbs() or n_nodes = c(theta = 41)", call. = FALSE)), "Use gibbs() or integral = list(theta = grid(41))", fixed = TRUE)
  expect_warning(in_new_words(warning("Give `n_iter`")), "Give `draws`", fixed = TRUE)
  expect_message(in_new_words(message("cond_ecm()")), "^ecm\\(\\)\n$")
  # The class of the warning is still there
  expect_warning(in_new_words(warn_as("jaba_boundary", "Use prior = \"map\"")), "Use ecm(\"map\")", fixed = TRUE, class = "jaba_boundary")
})

test_that("fit(graph, gibbs(align = TRUE)) aligns multi-chain label-switching", {
  set.seed(11)
  N <- 80L; J <- 6L
  z_true <- rep(1:2, each = N / 2L)
  p_true <- cbind(rep(0.15, J), rep(0.85, J))
  d <- c(list(N = N, J = J, al = c(1, 1)), as.list(expand.grid(person = seq_len(N), item = seq_len(J))))
  d$y <- rbinom(N * J, 1L, p_true[cbind(d$item, z_true[d$person])])
  m_lca <- jaba.graph::jaba_model({
    w ~ dirichlet(al)
    p ~ beta(1, 1, dim = c(J, 2))
    z ~ categorical(w, dim = N)
    y ~ bernoulli(p = p[item, z[person]], observed = TRUE)
  })
  g <- jaba.graph::jaba_graph(m_lca, d)
  s1 <- list(w = c(0.5, 0.5), p = cbind(rep(0.2, J), rep(0.8, J)))
  s2 <- list(w = c(0.5, 0.5), p = cbind(rep(0.8, J), rep(0.2, J)))
  f_al <- suppressWarnings(jaba.graph::fit(g, gibbs(draws = 200, warmup = 100, chains = 2, align = TRUE,
    control = list(mh = "rw"))))
  expect_true(is.list(f_al$alignment))
  expect_equal(f_al$alignment$n_groups, 1L)
  p_cols <- grep("^(w|p)\\[", colnames(f_al$draws))
  s <- summary(f_al, diagnostics = "rank")
  expect_lt(max(s$rhat[p_cols], na.rm = TRUE), 1.1)
  # align = FALSE leaves alignment NULL
  f_no <- suppressWarnings(jaba.graph::fit(g, gibbs(draws = 60, warmup = 30, chains = 2, align = FALSE)))
  expect_null(f_no$alignment)
})
