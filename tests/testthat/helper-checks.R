# 測試用的檢查工具

# 一次掃描的步驟，照執行順序
sweep_steps <- function(cm, plan = cond_plan(cm), mh = "newton") {
  s <- gibbs_steps(cm, gibbs_plan(plan, mh))
  data.frame(step = vapply(s, `[[`, "", "name"), update = vapply(s, `[[`, "", "update"), variables = vapply(s, \(x) paste(x$vars, collapse = ", "), ""))
}

# 批次平均的 Monte Carlo 標準誤
batch_mcse <- function(x, n_batches = 50) {
  size <- floor(length(x) / n_batches)
  stats::sd(colMeans(matrix(x[seq_len(size * n_batches)], size))) / sqrt(n_batches)
}

with_threads <- function(n, expr) {
  on.exit(RcppParallel::setThreadOptions(numThreads = "auto"))
  RcppParallel::setThreadOptions(numThreads = n)
  expr
}

# 模擬校準（Talts et al., 2018）：從先驗抽參數與資料，真值在後驗抽樣裡的名次應該是均勻的。
# 每個元素一個卡方檢定，回傳 Holm 校正後的 p 值。draws(cm) 給抽樣矩陣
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
