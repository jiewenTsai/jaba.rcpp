# Evaluating all nodes at once gives the same as a loop over the nodes; the graph at the level of declarations

test_that("all-node evaluation equals the per-node loop (objective, weights, normal CM step)", {
  cases <- list(list(model_hodina, sim_hodina(N = 40)), list(model_dina, sim_dina(N = 40)),
    list(model_sem_q, sim_sem()), list(model_lca, sim_lca()))
  for (cs in cases) {
    cm <- cond_model(cs[[1]], cs[[2]])
    plan <- cond_plan(cm)
    set.seed(1)
    v <- jitter_values(cm, cm$values)
    su <- ecm_setup(cm, plan, "map", NULL)
    su2 <- su
    su2$stacked <- node_stack(su, v)
    o1 <- ecm_objective(cm, su, v)
    o2 <- ecm_objective(cm, su2, v)
    expect_equal(o2$value, o1$value, tolerance = 1e-12)
    expect_equal(o2$weights, o1$weights, tolerance = 1e-12)
    for (b in plan[su$params]) {
      if (b$update != "normal") next
      expect_equal(cm_normal(cm, su2, b, v, o1$weights)[[b$var]], cm_normal(cm, su, b, v, o1$weights)[[b$var]],
        tolerance = 1e-12)
    }
  }
})

test_that("the nominal model with two abilities in one multi_normal() has the likelihood computed by hand", {
  set.seed(4)
  N <- 30
  J <- 4
  d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N), y = sample(1:3, N * J, TRUE), m0 = c(0, 0), S = matrix(c(1, 0.4, 0.4, 1), 2))
  cm <- cond_model(jaba.graph::jaba_model({
    a ~ normal(0, 1, dim = c(J, 3))
    b ~ normal(0, 1, dim = c(J, 3))
    cc ~ normal(0, 2, dim = c(J, 3))
    th ~ multi_normal(m0, cov = S, dim = N) |> quadrature()
    y ~ categorical(logit = a[item, ] * th[person, 1] + b[item, ] * th[person, 2] + cc[item, ], observed = TRUE)
  }), d)
  f <- suppressWarnings(cond_ecm(cm, prior = "ml", n_nodes = 15, max_iter = 2))
  v <- f$values
  x <- seq(-6, 6, length.out = 81)
  g <- as.matrix(expand.grid(x, x))
  w <- exp(-0.5 * rowSums((g %*% solve(d$S)) * g)) / (2 * pi * sqrt(det(d$S))) * (x[2] - x[1])^2
  L <- matrix(0, N, nrow(g))
  for (r in seq_along(d$y)) {
    Z <- outer(g[, 1], v$a[d$item[r], ]) + outer(g[, 2], v$b[d$item[r], ]) + rep(v$cc[d$item[r], ], each = nrow(g))
    L[d$person[r], ] <- L[d$person[r], ] + Z[, d$y[r]] - log(rowSums(exp(Z)))
  }
  expect_equal(utils::tail(f$objective, 1), sum(log(drop(exp(L) %*% w))), tolerance = 1e-4)
})
