# Convergence diagnostics: computed by the posterior package --------------------------------

# One row per element. draws is draws x elements, the chains one after another and of the same length.
# "rank" is rank-normalised (Vehtari et al., 2021); the ess of "classic" is the sum over the chains.
# For chains that do better than independent draws, posterior warns that the effective sample size is capped:
# this is not a problem and is not printed
draws_diagnostics <- function(draws, chain = NULL, type = c("rank", "classic")) {
  one <- switch(match.arg(type),
    rank = \(x) c(ess_bulk = posterior::ess_bulk(x), ess_tail = posterior::ess_tail(x), rhat = posterior::rhat(x)),
    classic = \(x) c(ess = sum(apply(x, 2, chain_ess)), rhat = posterior::rhat_basic(x)))
  n_chains <- if (is.null(chain)) 1L else length(unique(chain))
  out <- suppressWarnings(lapply(seq_len(ncol(draws)), \(j) one(matrix(draws[, j], ncol = n_chains))))
  data.frame(par = colnames(draws), do.call(rbind, out))
}

# Effective sample size of one chain, without splitting it in half
chain_ess <- function(x) suppressWarnings(posterior::ess_basic(x, split = FALSE))
