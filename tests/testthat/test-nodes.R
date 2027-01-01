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
