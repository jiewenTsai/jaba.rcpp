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

# ---- Category probabilities of ordinal items ----

# The log probabilities of the categories in each row (n_rows × K), written in R: the reference for the C++ kernel
ordinal_logp_r <- function(dist, eta, cut, disc = 1) {
  n <- length(eta)
  L <- ncol(cut)
  if (dist %in% c("dpcm", "dtppcm")) {
    disc <- matrix(disc, n, L)
    steps <- disc * (eta - cut)
    lp <- cbind(0, steps)
    if (L > 1) for (h in 2:L) lp[, h + 1] <- lp[, h] + steps[, h]
    m <- apply(lp, 1, max)
    return(lp - (m + log(rowSums(exp(lp - m)))))
  }
  # Cumulative model: P(y = k) = F(c_k - eta) - F(c_{k-1} - eta). The upper tail uses the form 1 - F, which is numerically
  # more stable
  z <- cut - eta
  lower <- if (dist == "dordlogit") \(q) stats::plogis(q, log.p = TRUE) else \(q) stats::pnorm(q, log.p = TRUE)
  upper <- if (dist == "dordlogit") \(q) stats::plogis(q, lower.tail = FALSE, log.p = TRUE) else
    \(q) stats::pnorm(q, lower.tail = FALSE, log.p = TRUE)
  lp <- matrix(0, n, L + 1)
  lp[, 1] <- lower(z[, 1])
  lp[, L + 1] <- upper(z[, L])
  if (L > 1) for (h in 2:L) {
    a <- z[, h - 1]
    b <- z[, h]
    # log(F(b) - F(a)), a < b: when both ends are in the right tail, subtract the upper tail probabilities
    right <- a > 0
    out <- numeric(n)
    out[!right] <- lower(b[!right]) + log1p(-exp(lower(a[!right]) - lower(b[!right])))
    out[right] <- upper(a[right]) + log1p(-exp(upper(b[right]) - upper(a[right])))
    out[!(b > a)] <- -Inf
    lp[, h] <- out
  }
  lp
}
