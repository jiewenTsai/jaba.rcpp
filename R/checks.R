# 通用檢查：任何規劃出來的模型都能跑，不用為每個模型手寫 ----------------------------

order_total_penalty <- function(cm, values) {
  out <- 0
  for (v in names(cm$ordered)) {
    out <- out + sum(order_penalty(cm, list(var = v, n_elem = length(values[[v]])), values[[v]]))
  }
  out
}

# 全模型的對數聯合密度（含 ordered() 錐限制）
full_logjoint <- function(cm, values, cut = NULL) {
  stoch <- setdiff(which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1))), cut)
  order_total_penalty(cm, values) + sum(vapply(stoch, \(k) sum(decl_loglik(cm, k, values)), numeric(1)))
}

