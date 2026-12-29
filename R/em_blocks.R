# 自己寫 E 步與 M 步時用的零件（set_step(method = "ecm")）---------------------------------------

#' Pieces of an EM algorithm for item responses
#'
#' Small functions for the E step and the M step of an item response model. Use them
#' in your own steps of an ECM fit: [set_step()] and [add_step()] on a
#' `cond_setup(cm, "ecm")`.
#'
#' * `cond_nodes()` gives Gauss-Hermite nodes for standard normal latent
#'   variables. For another mean and standard deviation use
#'   `mean + sd * nodes`; the weights stay.
#' * `cond_node_weights()` is the E step: the posterior weight of every node
#'   for every person, and the marginal log-likelihood.
#' * `cond_expected_pg()` is the expected value of a Polya-Gamma variable
#'   `PG(size, eta)`. It is the weight of a logit row in the M step.
#' * `cond_artificial_data()` gives the expected number of persons at every
#'   node, and of correct answers, for every item (Bock and Aitkin, 1981).
#' * `cond_item_step()` is one M step for the slopes and difficulties of
#'   `logit P(y = 1) = a (theta - b)`, from these numbers. It never lowers
#'   the expected log posterior.
#'
#' @param n Number of nodes in every dimension.
#' @param dim Number of latent variables.
#' @param loglik A matrix: the log-likelihood of every person (rows) at every
#'   node (columns), summed over the items.
#' @param log_prior The logarithm of the node weights: one number per node, or
#'   a matrix like `loglik`.
#' @param eta,size Linear predictor, and number of trials (1 for a binary
#'   answer).
#' @param y,item,person Answers in long format: 0 or 1, and the number of the
#'   item and of the person. Rows with `NA` in `y` are left out.
#' @param weights The posterior weights, persons in rows and nodes in columns.
#' @param sums The result of `cond_artificial_data()`.
#' @param a,b Current slopes and difficulties, one per item.
#' @param nodes The nodes (one latent variable), one number per column of
#'   `weights`.
#' @param prior_a,prior_b Mean and standard deviation of the normal priors of
#'   `a` (above 0) and `b`. `NULL` for no prior. Give the priors of the model,
#'   and `NULL` for a fit with `prior = "ml"`.
#' @return
#' * `cond_nodes()`: a list with `nodes` (a vector, or a matrix with one column
#'   per dimension), `weights` and `log_weights`.
#' * `cond_node_weights()`: a list with `weights`, `loglik` (one number) and
#'   `person_loglik`.
#' * `cond_artificial_data()`: a list with `n` and `r`, items in rows and nodes
#'   in columns.
#' * `cond_item_step()`: a list with `a` and `b`.
#' @references Bock, R. D., and Aitkin, M. (1981). Marginal maximum likelihood
#'   estimation of item parameters: Application of an EM algorithm.
#'   *Psychometrika, 46*(4), 443-459.
#' @examples
#' # An M step for the items of a 2PL model, in place of the built-in ones
#' set.seed(1)
#' N <- 300
#' J <- 5
#' d <- list(person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J)
#' d$y <- rbinom(N * J, 1, plogis(rnorm(N)[d$person] - seq(-1, 1, length.out = J)[d$item]))
#' m <- jaba.graph::jaba_model({
#'   a ~ normal(1, 1, dim = J, lower = 0)
#'   b ~ normal(0, 3, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
#' })
#' s <- set_step(cond_setup(cond_model(m, d), "ecm"), "items", function(ctx) {
#'   sums <- cond_artificial_data(ctx$data$y, ctx$data$item, ctx$data$person, ctx$weights)
#'   ctx$values[c("a", "b")] <- cond_item_step(sums, ctx$values$a, ctx$values$b, ctx$nodes[, 1])
#' }, replaces = c("a", "b"))
#' fit <- cond_fit(s)
#' fit
#'
#' # The E step at the solution: the marginal log-likelihood, as in logLik(fit)
#' grid <- cond_nodes(41)
#' v <- fit$values
#' eta <- outer(v$a, grid$nodes) - v$a * v$b               # items x nodes
#' ll <- rowsum(d$y * eta[d$item, ] - log1p(exp(eta[d$item, ])), d$person)
#' cond_node_weights(ll, grid$log_weights)$loglik
#' logLik(fit)
#' @name em-blocks
NULL

#' @rdname em-blocks
#' @export
cond_nodes <- function(n = 21, dim = 1) {
  for (x in list(n, dim)) if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < 1 || x != round(x)) {
    stop("jaba: `n` and `dim` must be whole numbers, 1 or more", call. = FALSE)
  }
  if (n^dim > 1e6) stop(sprintf("jaba: %d nodes in %d dimensions are %.0f points; use fewer nodes", n, dim, n^dim), call. = FALSE)
  gh <- gauss_hermite(n)
  if (dim == 1) return(list(nodes = gh$nodes, weights = gh$weights, log_weights = log(gh$weights)))
  grid <- unname(as.matrix(expand.grid(rep(list(gh$nodes), dim))))
  lw <- rowSums(log(as.matrix(expand.grid(rep(list(gh$weights), dim)))))
  list(nodes = grid, weights = exp(lw), log_weights = lw)
}

#' @rdname em-blocks
#' @export
cond_node_weights <- function(loglik, log_prior) {
  if (!is.matrix(loglik)) stop("jaba: `loglik` must be a matrix, persons in rows and nodes in columns", call. = FALSE)
  if (is.matrix(log_prior)) {
    if (!identical(dim(log_prior), dim(loglik))) stop("jaba: `log_prior` must have the same rows and columns as `loglik`", call. = FALSE)
    joint <- loglik + log_prior
  } else {
    if (length(log_prior) != ncol(loglik)) {
      stop(sprintf("jaba: `log_prior` has %d numbers but `loglik` has %d nodes (columns)", length(log_prior), ncol(loglik)), call. = FALSE)
    }
    joint <- sweep(loglik, 2, log_prior, "+")
  }
  ll <- row_logsumexp(joint)
  list(weights = exp(joint - ll), loglik = sum(ll), person_loglik = ll)
}

#' @rdname em-blocks
#' @export
cond_expected_pg <- function(eta, size = 1) {
  if (!is.numeric(eta) || !is.numeric(size) || any(size < 0, na.rm = TRUE)) {
    stop("jaba: cond_expected_pg() needs numbers for `eta` and a `size` that is not negative", call. = FALSE)
  }
  pg_mean(size, eta)
}

#' @rdname em-blocks
#' @export
cond_artificial_data <- function(y, item, person, weights) {
  n <- length(y)
  if (length(item) != n || length(person) != n) stop("jaba: `y`, `item` and `person` must have the same length", call. = FALSE)
  if (!is.matrix(weights)) stop("jaba: `weights` must be a matrix, persons in rows and nodes in columns", call. = FALSE)
  if (any(!y %in% c(0, 1, NA))) stop("jaba: `y` must be 0, 1 or NA", call. = FALSE)
  if (!all(person %in% seq_len(nrow(weights)))) {
    stop(sprintf("jaba: `person` must be a row number of `weights`, 1 to %d", nrow(weights)), call. = FALSE)
  }
  J <- max(item)
  if (!is.numeric(item) || any(item < 1 | item != round(item))) stop("jaba: `item` must be 1, 2, ...", call. = FALSE)
  keep <- !is.na(y)
  by_item <- \(rows) sum_by_nodes(weights[person[rows], , drop = FALSE], item[rows], J)
  zero <- matrix(0, J, ncol(weights))
  right <- which(keep & y == 1)
  list(n = if (any(keep)) by_item(which(keep)) else zero, r = if (length(right) > 0) by_item(right) else zero)
}

#' @rdname em-blocks
#' @export
cond_item_step <- function(sums, a, b, nodes, prior_a = c(1, 1), prior_b = c(0, 3)) {
  J <- nrow(sums$n)
  if (length(a) != J || length(b) != J) {
    stop(sprintf("jaba: `a` and `b` need one number per item: %d items, but %d and %d numbers", J, length(a), length(b)), call. = FALSE)
  }
  if (length(nodes) != ncol(sums$n)) {
    stop(sprintf("jaba: `nodes` has %d numbers but the weights have %d nodes", length(nodes), ncol(sums$n)), call. = FALSE)
  }
  for (p in list(prior_a, prior_b)) if (!is.null(p) && (!is.numeric(p) || length(p) != 2 || !isTRUE(p[2] > 0))) {
    stop("jaba: `prior_a` and `prior_b` must be c(mean, sd) or NULL", call. = FALSE)
  }
  theta <- matrix(nodes, J, length(nodes), byrow = TRUE)
  w <- cond_expected_pg(a * (theta - b), sums$n)
  kappa <- sums$r - sums$n / 2
  if (is.null(prior_a) && is.null(prior_b)) {
    # 沒有先驗：a 與截距 d = -a b 的加權最小平方，一步到位
    s0 <- rowSums(w)
    s1 <- rowSums(w * theta)
    s2 <- rowSums(w * theta^2)
    t0 <- rowSums(kappa)
    t1 <- rowSums(kappa * theta)
    det <- s0 * s2 - s1^2
    a_new <- (s0 * t1 - s1 * t0) / det
    ok <- is.finite(a_new) & a_new > 1e-6
    # 斜率會變成負的題目：斜率不動，難度取給定斜率的最大值
    a_new[!ok] <- a[!ok]
    return(list(a = a_new, b = (a_new * s1 - t0) / (a_new * s0)))
  }
  flat <- c(0, Inf)
  pa <- prior_a %||% flat
  pb <- prior_b %||% flat
  a_new <- (rowSums(kappa * (theta - b)) + pa[1] / pa[2]^2) / (rowSums(w * (theta - b)^2) + 1 / pa[2]^2)
  a_new <- pmax(a_new, 1e-6)
  b_new <- (rowSums(a_new^2 * w * theta - a_new * kappa) + pb[1] / pb[2]^2) / (a_new^2 * rowSums(w) + 1 / pb[2]^2)
  list(a = a_new, b = b_new)
}
