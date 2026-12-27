fg_data <- function(N = 80, J = 4) {
  set.seed(1)
  d <- c(list(N = N, J = J), as.list(expand.grid(person = seq_len(N), item = seq_len(J))))
  d$y <- rbinom(N * J, 1, plogis(rnorm(N)[d$person] - seq(-1, 1, length.out = J)[d$item]))
  d
}
fg_rasch <- jaba.ir::jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

test_that("fit(graph, ecm()) gives the numbers of cond_ecm()", {
  d <- fg_data()
  g <- jaba.ir::jaba_graph(fg_rasch, d)
  m <- jaba.ir::integrate_out(g, theta)
  cm <- cond_model(jaba.ir::dsl_set_inference(fg_rasch, theta = "quadrature"), d)
  expect_identical(jaba.ir::fit(m, ecm())$values, cond_ecm(cm)$values)
  expect_identical(jaba.ir::fit(m, ecm("ml", jaba.ir::quadrature(41)))$values, cond_ecm(cm, prior = "ml", n_nodes = 41)$values)
  expect_identical(jaba.ir::fit(m, ecm(integral = jaba.ir::grid(61)))$values, cond_ecm(cm, adaptive = FALSE, n_nodes = 61)$values)
  s <- list(b = rep(.1, 4))
  start <- cm$values
  start$b[] <- .1
  expect_identical(jaba.ir::fit(m, ecm(start = s))$values, cond_ecm(cm, init = start)$values)
  expect_error(jaba.ir::fit(m, ecm(start = list(bb = 1))), "`start` names `bb`", fixed = TRUE)
  expect_error(jaba.ir::fit(m, ecm(start = list(b = 1))), "must have 4 values", fixed = TRUE)
  expect_error(ecm(control = list(n_nodes = 5)), "`control` has no setting `n_nodes`", fixed = TRUE)
  expect_error(jaba.ir::fit(g, ecm()), "Run: fit(g |> integrate_out(theta), ecm())", fixed = TRUE)
})

test_that("fit(graph, gibbs()) gives the draws of cond_gibbs()", {
  d <- fg_data()
  g <- jaba.ir::jaba_graph(fg_rasch, d)
  run <- function(e) {
    set.seed(5)
    e
  }
  expect_identical(run(jaba.ir::fit(g, gibbs(draws = 60, warmup = 20, chains = 1)))$draws,
    run(cond_gibbs(cond_model(fg_rasch, d), n_iter = 60, n_burn = 20, chains = 1))$draws)
  marked <- cond_model(jaba.ir::dsl_set_inference(fg_rasch, theta = "quadrature"), d)
  expect_identical(run(jaba.ir::fit(jaba.ir::integrate_out(g, theta), gibbs(draws = 60, warmup = 20, chains = 1)))$draws,
    run(cond_gibbs(marked, n_iter = 60, n_burn = 20, chains = 1, collapse = TRUE))$draws)
  plain <- cond_model(fg_rasch, d)
  expect_identical(run(jaba.ir::fit(jaba.ir::cut_from(g, theta, y), gibbs(draws = 60, warmup = 20, chains = 1)))$draws,
    run(cond_gibbs(plain, plan = cond_plan(plain, cut = list(theta = "y")), n_iter = 60, n_burn = 20, chains = 1))$draws)
  expect_error(gibbs(objective = "ml"), "gibbs() has no `objective`", fixed = TRUE)
})

test_that("fit() says when all persons share one grid, and its messages use the names of fit()", {
  set.seed(1)
  d <- c(list(N = 60, J = 3, al = c(1, 1), t = rnorm(180), y = rbinom(180, 1, .5)), as.list(expand.grid(person = 1:60, item = 1:3)))
  both <- jaba.ir::jaba_model({
    p ~ dirichlet(al)
    b ~ normal(0, 1, dim = c(J, 2))
    z ~ categorical(p, dim = N)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item, z[person]], observed = TRUE)
  })
  start <- list(b = cbind(rep(-1, 3), rep(1, 3)))
  g <- jaba.ir::jaba_graph(both, d) |> jaba.ir::integrate_out(z, theta)
  expect_message(suppressWarnings(jaba.ir::fit(g, ecm(start = start, max_iter = 3))), "discrete and continuous variables are summed out together", fixed = TRUE)
  expect_error(in_new_words(stop("Use cond_gibbs() or n_nodes = c(theta = 41)", call. = FALSE)), "Use gibbs() or integral = list(theta = grid(41))", fixed = TRUE)
  expect_warning(in_new_words(warning("Give `init`")), "Give `start`", fixed = TRUE)
  expect_message(in_new_words(message("cond_ecm()")), "^ecm\\(\\)\n$")
})
