# SBC of gibbs() on a 2PL model:
#   Rscript bench/sbc/sbc_gibbs_2pl.R [n_rep = 500] [cores = 6]
# a, b, theta are normal blocks given Polya-Gamma variables (a truncated at 0); theta is sampled.
suppressPackageStartupMessages({library(jaba.graph); library(jaba.rcpp)})
RcppParallel::setThreadOptions(numThreads = 1)   # one thread per replication; the replications run in parallel
here <- local({a <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else "bench/sbc"})
source(file.path(here, "sbc_common.R"))
args <- commandArgs(TRUE)
n_rep <- if (length(args) >= 1) as.integer(args[1]) else 500L
cores <- if (length(args) >= 2) as.integer(args[2]) else 6L
name <- if (length(args) >= 3) args[3] else "gibbs_2pl_gibbs"

set <- list(N = 100L, J = 5L, n_iter = 5000L, n_burn = 1000L, retry_mult = 4L, seed0 = 20261224L,
  call = "fit(g, gibbs(draws = 5000, warmup = 1000, chains = 1))")
model <- jaba.graph::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})
N <- set$N
J <- set$J
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)

# normal(m, s) truncated to (0, Inf), by rejection
rtnorm0 <- function(n, m, s) {
  x <- numeric(0)
  while (length(x) < n) {
    z <- stats::rnorm(4 * n, m, s)
    x <- c(x, z[z > 0])
  }
  x[seq_len(n)]
}
# complete-data log-likelihood log p(y | a, b, theta)
loglik_full <- function(a, b, theta, y) {
  eta <- a[item] * (theta[person] - b[item])
  sum(y * eta - log1p(exp(eta)))
}

one <- function(i, seed) {
  set.seed(seed)
  a <- rtnorm0(J, 1, 0.5)
  b <- stats::rnorm(J, 0, 1.5)
  theta <- stats::rnorm(N)
  y <- stats::rbinom(N * J, 1, stats::plogis(a[item] * (theta[person] - b[item])))
  g <- jaba_graph(model, list(y = y, person = person, item = item, N = N, J = J))
  ia <- paste0("a[", seq_len(J), "]")
  ib <- paste0("b[", seq_len(J), "]")
  it <- paste0("theta[", seq_len(N), "]")
  for (mult in c(1L, set$retry_mult)) {
    f <- fit(g, gibbs(draws = set$n_iter * mult, warmup = set$n_burn, chains = 1, align = FALSE))
    d <- f$draws
    q <- cbind(d[, c("a[1]", "a[2]", "b[1]", "b[2]", "theta[1]")], theta_sd = apply(d[, it], 1, stats::sd),
      loglik = vapply(seq_len(nrow(d)), function(r) loglik_full(d[r, ia], d[r, ib], d[r, it], y), numeric(1)))
    truth <- c(a[1], a[2], b[1], b[2], theta[1], stats::sd(theta), loglik_full(a, b, theta, y))
    th <- sbc_thin(q)
    qk <- q[th$keep, , drop = FALSE]
    if (th$ok) break
  }
  info <- list(n_iter = set$n_iter * mult, spacing = th$spacing, tau_max = th$tau_max, ratio = th$ratio, ok = th$ok)
  list(ranks = sbc_rank(qk, truth), info = info)
}

dir.create(file.path(here, "results"), showWarnings = FALSE)
log <- file.path(here, "results", paste0(name, ".log"))
unlink(log)
t0 <- proc.time()[["elapsed"]]
res <- sbc_run(one, n_rep, set$seed0, cores, log)
sbc_finish(res, name, here, "jaba gibbs(), 2PL", set,
  proc.time()[["elapsed"]] - t0)
