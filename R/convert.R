# 轉成 coda 與 posterior 的物件 -----------------------------------------------------------

# 每條鏈一個矩陣，長度相同。回呼提早結束時各鏈長度不同，取最短的
chain_draws <- function(fit) {
  if (ncol(fit$draws) == 0) stop("jaba: no variable was stored; give `monitor` in cond_gibbs()", call. = FALSE)
  chain <- fit$chain %||% rep(1L, nrow(fit$draws))
  parts <- lapply(unique(chain), \(k) fit$draws[chain == k, , drop = FALSE])
  n <- vapply(parts, nrow, integer(1))
  if (length(unique(n)) > 1) message(sprintf("jaba: the chains have different lengths; the first %d draws of each are used", min(n)))
  lapply(parts, \(x) x[seq_len(min(n)), , drop = FALSE])
}

#' Draws for coda and posterior
#'
#' `coda::as.mcmc.list()` and `posterior::as_draws()` work on the result of
#' [cond_gibbs()] and [cond_fit()], with one chain per chain. So the functions
#' of these packages can be used on the draws, such as
#' `posterior::summarise_draws(posterior::as_draws(fit))` or
#' `coda::gelman.diag(coda::as.mcmc.list(fit))`.
#'
#' @param x Draws from [cond_gibbs()] or [cond_fit()].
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
