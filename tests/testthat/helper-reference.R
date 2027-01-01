# Independent computations for reference: nodes and likelihoods written by hand, without the package

# Gauss-Hermite nodes for the standard normal (Golub-Welsch)
ref_gh <- function(n) {
  J <- matrix(0, n, n)
  i <- seq_len(n - 1)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}

# sum_i log sum_q w_q exp(L[i, q])
ref_log_marginal <- function(L, w) {
  m <- apply(L, 1, max)
  sum(m + log(drop(exp(L - m) %*% w)))
}

ref_gradient <- function(f, p, eps = 1e-5) {
  vapply(seq_along(p), \(j) {
    e <- replace(numeric(length(p)), j, eps)
    (f(p + e) - f(p - e)) / (2 * eps)
  }, numeric(1))
}
