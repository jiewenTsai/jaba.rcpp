# Conversion to objects of coda --------------------------------------------

# One matrix per chain
chain_draws <- function(fit) {
  if (ncol(fit$draws) == 0) stop("jaba: no variable was stored; run gibbs() again without control = list(monitor = character())", call. = FALSE)
  chain <- fit$chain %||% rep(1L, nrow(fit$draws))
  lapply(unique(chain), \(k) fit$draws[chain == k, , drop = FALSE])
}

#' Draws for coda
#'
#' `coda::as.mcmc.list()` works on the result of `fit(g, gibbs())`, one chain per chain, so the functions of coda can be used on
#' the draws, such as `coda::gelman.diag(coda::as.mcmc.list(fit))`. For posterior see [jaba.graph::as_draws.jaba_graph_fit()].
#'
#' @param x The result of `fit(g, gibbs())`.
#' @param ... Not used.
#' @return An `mcmc.list`.
#' @name jaba-convert
#' @exportS3Method coda::as.mcmc.list
as.mcmc.list.jaba_cond_gibbs <- function(x, ...) {
  s <- x$resume$settings
  thin <- s$thin %||% 1L
  coda::mcmc.list(lapply(chain_draws(x), coda::mcmc, start = (s$n_burn %||% 0L) + thin, thin = thin))
}
