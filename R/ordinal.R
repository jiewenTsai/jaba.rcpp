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

# The log probabilities of all categories in each row (n_rows × K), from the same kernel
ordinal_logp <- function(dist, eta, cut, disc = 1) {
  n <- length(eta)
  matrix(vapply(seq_len(ncol(cut) + 1), \(h) as.vector(ordinal_chosen(dist, eta, cut, disc, rep(h, n))), numeric(n)), n)
}

ordinal_decl_loglik <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  a <- ordinal_args(cm, k, values)
  .ordinal_loglik(ordinal_type(d$dist), dbl(a$eta), dbl(a$cut), dbl(as.matrix(a$disc)), dbl(decl_target(cm, k, values)))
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
