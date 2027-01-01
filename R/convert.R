# Conversion to objects of coda and posterior --------------------------------------------

# One matrix per chain
chain_draws <- function(fit) {
  if (ncol(fit$draws) == 0) stop("jaba: no variable was stored; run gibbs() again without control = list(monitor = character())", call. = FALSE)
  chain <- fit$chain %||% rep(1L, nrow(fit$draws))
  lapply(unique(chain), \(k) fit$draws[chain == k, , drop = FALSE])
}

#' Draws for coda and posterior
#'
#' `coda::as.mcmc.list()` and `posterior::as_draws()` work on the result of
#' `fit(g, gibbs())`, one chain per chain. So the functions
#' of these packages can be used on the draws, such as
#' `posterior::summarise_draws(posterior::as_draws(fit))` or
#' `coda::gelman.diag(coda::as.mcmc.list(fit))`.
#'
#' @param x The result of `fit(g, gibbs())`.
#' @param ... Not used.
#' @return An `mcmc.list`, or a `draws_array`.
#' @name jaba-convert
#' @exportS3Method coda::as.mcmc.list
as.mcmc.list.jaba_cond_gibbs <- function(x, ...) {
  s <- x$resume$settings
  thin <- s$thin %||% 1L
  coda::mcmc.list(lapply(chain_draws(x), coda::mcmc, start = (s$n_burn %||% 0L) + thin, thin = thin))
}

#' @rdname jaba-convert
#' @exportS3Method posterior::as_draws
as_draws.jaba_cond_gibbs <- function(x, ...) {
  parts <- chain_draws(x)
  a <- array(unlist(parts), c(nrow(parts[[1]]), ncol(parts[[1]]), length(parts)))
  a <- aperm(a, c(1, 3, 2))
  dimnames(a) <- list(iteration = NULL, chain = NULL, variable = colnames(parts[[1]]))
  posterior::as_draws_array(a)
}
