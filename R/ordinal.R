# Items with several categories: ordinal responses (cumulative logit / probit of the GRM), partial credit (PCM, GPCM,
# TPPCM), nominal responses (NRM, categorical(logit = ...)).
#
# The IR of jaba.graph:
# - dordlogit(eta, cut), dordprobit(eta, cut): categories 1..K, P(y <= k) = F(cut[k] - eta)
# - dpcm(eta, cut, disc): log P(y = k) ∝ sum_{h < k} disc * (eta - cut[h])
# - dtppcm(eta, cut, disc): as above, with one disc per step (disc[h])
# - dcatlogit(z): log P(y = k) = z[k] - logsumexp(z)
# cut, disc and z are a vector in each row; evaluation as a whole column gives an n_rows × L matrix.
# The family of these declarations is general: the parameters they read use MH in Gibbs, and CM steps with numerical
# Newton in ECM.

ordinal_dists <- c("dordlogit", "dordprobit", "dpcm", "dtppcm")

is_ordinal_dist <- function(dist) dist %in% ordinal_dists

# Evaluate an expression of declaration k as a whole column, one vector of length L per row: returns n_rows × L.
# When the vectorised evaluation fails, evaluate row by row (slow, but always right)
eval_decl_mat <- function(cm, k, expr, values) {
  d <- cm$ir$decls[[k]]
  n <- d$n_rows
  out <- tryCatch(eval_rows(cm, k, expr, values, vector_eval(cm, k, expr)), error = function(e) NULL)
  if (!is.null(out)) {
    if (is.matrix(out) && nrow(out) == n) return(dbl(if (is.null(dimnames(out))) out else unname(out)))
    out <- as.numeric(out)
    if (!any(all.vars(expr) %in% d$index_names)) return(matrix(out, n, length(out), byrow = TRUE))
    if (length(out) == n) return(matrix(out, n, 1))
  }
  eval_rows_vec(cm, k, expr, values)
}

# The log probabilities of the categories in each row of an ordinal or partial credit declaration (n_rows × K)
ordinal_logp <- function(dist, eta, cut, disc = 1) {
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

ordinal_args <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  a <- jaba.graph::ir_dist_args(d)
  list(
    eta = eval_decl(cm, k, a$eta, values),
    cut = eval_decl_mat(cm, k, a$cut, values),
    disc = if (is.null(a$disc)) 1 else eval_decl_mat(cm, k, a$disc, values)
  )
}

ordinal_type <- function(dist) c(dpcm = 0L, dtppcm = 0L, dordlogit = 1L, dordprobit = 2L)[[dist]]

# The log probability of the chosen category (C++, no need to compute the whole category matrix)
ordinal_chosen <- function(dist, eta, cut, disc, x) {
  .ordinal_loglik_nodes(ordinal_type(dist), dbl(as.matrix(eta)), dbl(cut), dbl(as.matrix(disc)), dbl(x))
}

ordinal_decl_loglik <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  a <- ordinal_args(cm, k, values)
  .ordinal_loglik(ordinal_type(d$dist), dbl(a$eta), dbl(a$cut), dbl(as.matrix(a$disc)), dbl(decl_target(cm, k, values)))
}

ordinal_decl_simulate <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  a <- ordinal_args(cm, k, values)
  draw_rows_cat(ordinal_logp(d$dist, a$eta, a$cut, a$disc))
}

# ECM: the log-likelihood at all nodes (n_rows × Q). When cut or disc reads an integrated variable they differ between
# nodes, and NULL is returned (loop over the nodes)
ordinal_loglik_nodes <- function(cm, setup, k, values, stacked) {
  d <- cm$ir$decls[[k]]
  a <- jaba.graph::ir_dist_args(d)
  vars <- names(stacked)
  if (any(unlist(lapply(list(a$cut, a$disc), all.vars)) %in% vars)) return(NULL)
  eta <- eval_decl_nodes(cm, setup, k, a$eta, values, stacked)
  if (is.null(eta)) return(NULL)
  cut <- eval_decl_mat(cm, k, a$cut, values)
  disc <- if (is.null(a$disc)) 1 else eval_decl_mat(cm, k, a$disc, values)
  ordinal_chosen(d$dist, eta, cut, disc, decl_target(cm, k, values))
}

# The log-likelihood of the NRM (categorical(logit = ...)) at all nodes. With only one integrated variable, in which the
# logits are affine:
# z = A + B theta; A and B are evaluated once each, then logsumexp is computed at each node. Returns NULL when this does
# not hold (loop over the nodes)
cat_loglik_nodes <- function(cm, setup, k, values, stacked) {
  d <- cm$ir$decls[[k]]
  if (d$dist != "dcatlogit" || is.null(setup$latent_children) || !is.null(setup$freq)) return(NULL)
  z <- jaba.graph::ir_dist_args(d)$z
  v <- intersect(all.vars(z), names(stacked))
  if (length(v) != 1) return(NULL)
  ch <- Find(\(c) c$decl == k && identical(c$var, v), setup$latent_children)
  # A class variable inside the index (lg[item, z[person], ]) can only take the values 1..K, and linearity has no meaning
  if (is.null(ch) || anyNA(ch$elem) || is_discrete_var(cm, v)) return(NULL)
  at <- function(x) {
    values[[v]][] <- x
    eval_decl_mat(cm, k, z, values)
  }
  A <- at(0)
  B <- at(1) - A
  Q <- nrow(setup$nodes)
  if (!affine_in(z, v)) return(NULL)
  # The coefficients must also be accurate at large values
  for (x in c(range(stacked[[v]]), -0.7, 2)) {
    if (!isTRUE(max(abs(at(x) - (A + x * B))) <= 1e-8 * (1 + abs(x)) * (1 + max(abs(A), abs(B))))) return(NULL)
  }
  th <- matrix(stacked[[v]], length(values[[v]]), Q)[ch$elem, , drop = FALSE]
  x <- decl_target(cm, k, values)
  n <- nrow(A)
  K <- ncol(A)
  ok <- !is.na(x) & x >= 1 & x <= K & x == round(x)
  pick <- cbind(seq_len(n)[ok], x[ok])
  out <- matrix(-Inf, n, Q)
  for (q in seq_len(Q)) {
    Z <- A + B * th[, q]
    m <- Z[, 1]
    if (K > 1) for (j in 2:K) m <- pmax(m, Z[, j])
    out[ok, q] <- Z[pick] - (m[ok] + log(rowSums(exp(Z - m)))[ok])
  }
  out
}
