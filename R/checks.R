# General checks: they run for any planned model, nothing has to be written by hand for each model ---

order_total_penalty <- function(cm, values) {
  out <- 0
  for (v in names(cm$ordered)) {
    out <- out + sum(order_penalty(cm, list(var = v, n_elem = length(values[[v]])), values[[v]]))
  }
  out
}

# Log joint density of the whole model (including the cone constraint of ordered())
full_logjoint <- function(cm, values, cut = NULL) {
  stoch <- setdiff(which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1))), cut)
  order_total_penalty(cm, values) + sum(vapply(stoch, \(k) sum(decl_loglik(cm, k, values)), numeric(1)))
}

