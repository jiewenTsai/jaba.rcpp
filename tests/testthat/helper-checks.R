# Checking tools for the tests

# Steps of one sweep, in the order in which they run
sweep_steps <- function(cm, plan = cond_plan(cm), mh = "newton") {
  s <- gibbs_steps(cm, gibbs_plan(plan, mh))
  data.frame(step = vapply(s, `[[`, "", "name"), update = vapply(s, `[[`, "", "update"), variables = vapply(s, \(x) paste(x$vars, collapse = ", "), ""))
}

# A plan with given joint steps: each group of joint is drawn together, and marginalize = list(theta = "zeta")
# integrates zeta out when theta is drawn. The package itself only finds steps automatically and joins blocks for
# cut; this calls normal_group() and item_group() directly, and the other blocks are paired automatically as before
plan_joint <- function(cm, joint = list(), marginalize = list()) {
  plan <- cond_plan(cm)
  blocks <- unclass(plan)
  # A variable that is fixed as a whole is not drawn
  joint <- Filter(\(x) length(x) > 1, lapply(joint, setdiff, y = names(held_whole(cm))))
  asked <- lapply(c(joint, as.list(setdiff(names(marginalize), unlist(joint)))), \(vars) {
    z <- unique(unlist(marginalize[vars], use.names = FALSE))
    item <- if (length(vars) == 2 && is.null(z)) item_group(cm, blocks[[vars[1]]], blocks[[vars[2]]])
    item %||% normal_group(cm, blocks, vars, z)
  })
  left <- \(groups) blocks[setdiff(names(blocks), unlist(lapply(groups, \(g) c(g$vars, g$out))))]
  items <- find_item_groups(cm, left(asked))
  attr(plan, "groups") <- c(items, find_line_groups(cm, left(c(items, asked))), asked)
  plan
}

# Monte Carlo standard error by batch means
batch_mcse <- function(x, n_batches = 50) {
  size <- floor(length(x) / n_batches)
  stats::sd(colMeans(matrix(x[seq_len(size * n_batches)], size))) / sqrt(n_batches)
}

with_threads <- function(n, expr) {
  on.exit(RcppParallel::setThreadOptions(numThreads = "auto"))
  RcppParallel::setThreadOptions(numThreads = n)
  expr
}

# Simulation-based calibration (Talts et al., 2018): parameters and data are drawn from the prior, and the rank of the
# true value among the posterior draws should be uniform.
# One chi-squared test per element; returns p values after Holm's correction. draws(cm) gives the matrix of draws
calibration_p <- function(cm, draws, n_rep, n_draws, bins = 10) {
  observed <- intersect(observed_targets(cm), names(cm$source$data))
  ranks <- lapply(seq_len(n_rep), \(r) {
    truth <- simulate_values(cm, cm$values, cm$held_data)
    now <- cm$source$data
    now[observed] <- truth[observed]
    D <- draws(cond_model(cm$source$model, now))
    D <- D[round(seq(1, nrow(D), length.out = n_draws)), , drop = FALSE]
    at <- unlist(lapply(cm$est_vars, \(v) stats::setNames(as.vector(truth[[v]]), elem_names(v, length(truth[[v]]), cm))))
    colSums(sweep(D, 2, at[colnames(D)], "<"))
  })
  ranks <- do.call(rbind, ranks)
  moves <- apply(ranks, 2, \(x) length(unique(x)) > 1)
  p <- apply(ranks[, moves, drop = FALSE], 2, \(x) stats::chisq.test(table(cut(x, seq(-0.5, n_draws + 0.5, length.out = bins + 1))))$p.value) |> suppressWarnings()
  stats::p.adjust(p, "holm")
}
