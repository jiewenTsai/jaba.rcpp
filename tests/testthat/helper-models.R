# Small models and data for the tests (2PL, probit, lognormal response times)
sim_2pl <- function(N = 60, J = 5, seed = 1) {
  set.seed(seed)
  theta <- stats::rnorm(N)
  a <- stats::runif(J, 0.7, 1.5)
  b <- stats::rnorm(J)
  person <- rep(seq_len(N), times = J)
  item <- rep(seq_len(J), each = N)
  eta <- a[item] * (theta[person] - b[item])
  list(
    y = stats::rbinom(N * J, 1, stats::plogis(eta)),
    log_t = stats::rnorm(N * J, 0.5 - 0.3 * theta[person], 0.6),
    person = person,
    item = item,
    N = N,
    J = J
  )
}

model_2pl <- jaba.graph::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})

model_probit_ln <- jaba.graph::jaba_model({
  a ~ lognormal(0, 0.5, dim = J)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(probit = a[item] * (theta[person] - b[item]), observed = TRUE)
})

model_rt <- jaba.graph::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  beta ~ normal(0, 1, dim = J)
  theta ~ normal(0, 1, dim = N)
  tau ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - tau[person] + 0.3 * theta[person], 0.6, observed = TRUE)
})

tol_constant_spread <- 1e-8
z_max <- 4.5

# Gamma priors for precisions: tau is the precision of the response times of each item, phi the precision of beta
# (hierarchical)
model_prec <- jaba.graph::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  phi ~ gamma(3, 2)
  beta ~ normal(0, 1 / sqrt(phi), dim = J)
  tau ~ gamma(3, 2, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - 0.3 * theta[person], 1 / sqrt(tau[item]), observed = TRUE)
})

# The same, with theta integrated out (marginal ML by ECM) and without the hierarchy of phi
model_prec_q <- jaba.graph::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  beta ~ normal(0, 1, dim = J)
  tau ~ gamma(3, 2, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - 0.3 * theta[person], 1 / sqrt(tau[item]), observed = TRUE)
})

# Inverse Gamma prior for variances (the DSL of jaba.graph must have inv_gamma(): branch feat/inv-gamma, after 0.4.0)
has_inv_gamma <- "inv_gamma" %in% names(jaba.graph::dsl_dists)

model_var <- jaba.graph::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  psi ~ inv_gamma(3, 2)
  beta ~ normal(0, sqrt(psi), dim = J)
  s2 ~ inv_gamma(3, 2, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - 0.3 * theta[person], sqrt(s2[item]), observed = TRUE)
})

model_var_q <- jaba.graph::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  beta ~ normal(0, 1, dim = J)
  s2 ~ inv_gamma(3, 2, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - 0.3 * theta[person], sqrt(s2[item]), observed = TRUE)
})

# ---- Discrete classes: LCA, GMM, binary attributes --------------------------------------

# Latent class data: K classes, each with its own probabilities of a correct answer to the items
sim_lca <- function(N = 200, J = 6, w = c(0.6, 0.4), seed = 1) {
  set.seed(seed)
  K <- length(w)
  p <- matrix(stats::runif(J * K), J, K)
  p[, 1] <- seq(0.15, 0.35, length.out = J)
  if (K > 1) p[, K] <- seq(0.85, 0.65, length.out = J)
  cls <- sample(K, N, replace = TRUE, prob = w)
  person <- rep(seq_len(N), times = J)
  item <- rep(seq_len(J), each = N)
  list(y = stats::rbinom(N * J, 1, p[cbind(item, cls[person])]), person = person, item = item,
    N = N, J = J, K = K, p_true = p, cls_true = cls)
}

model_lca <- jaba.graph::jaba_model({
  w ~ dirichlet(rep(1, K))
  p ~ beta(1, 1, dim = c(J, K))
  cls ~ categorical(w, dim = N) |> enumerate()
  y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)
})

# One-dimensional Gaussian mixture: different class means, common variance
sim_gmm <- function(N = 300, mu = c(-2, 2), w = c(0.5, 0.5), sd = 1, seed = 1) {
  set.seed(seed)
  z <- sample(length(mu), N, replace = TRUE, prob = w)
  list(x = stats::rnorm(N, mu[z], sd), N = N, K = length(mu), z_true = z)
}

model_gmm <- jaba.graph::jaba_model({
  w ~ dirichlet(rep(2, K))
  mu ~ normal(0, 5, dim = K)
  s2 ~ inv_gamma(3, 2)
  z ~ categorical(w, dim = N) |> enumerate()
  x ~ normal(mu[z], sqrt(s2), observed = TRUE)
})

# Binary attributes (the skeleton of DINA): al[i, j] is whether person i has attribute j; item j depends only on
# attribute j, guessing 0.2, and 0.8 with the attribute
model_attr <- jaba.graph::jaba_model({
  pa ~ beta(2, 2, dim = J)
  al ~ bernoulli(pa, dim = c(N, J))
  y ~ bernoulli(p = 0.2 + 0.6 * al[person, item], observed = TRUE)
})

# ---- Multivariate normal: CFA, multidimensional IRT ------------------------------------

# Two-factor CFA data: one factor per item, factor correlation 0.5
sim_cfa <- function(N = 300, J = 6, seed = 1) {
  set.seed(seed)
  fac <- rep(1:2, each = J / 2)
  Phi <- matrix(c(1, 0.5, 0.5, 1), 2)
  eta <- matrix(stats::rnorm(N * 2), N) %*% chol(Phi)
  lam <- rep(c(1, 0.8, 1.2), length.out = J)
  nu <- seq(-0.5, 0.5, length.out = J)
  person <- rep(seq_len(N), times = J)
  item <- rep(seq_len(J), each = N)
  list(y = stats::rnorm(N * J, nu[item] + lam[item] * eta[cbind(person, fac[item])], sqrt(0.4)),
    person = person, item = item, fac = fac, N = N, J = J, zero = c(0, 0), I2 = diag(2),
    R = Phi, lam_true = lam, eta_true = eta)
}

model_cfa <- jaba.graph::jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N)
  y ~ normal(nu[item] + lam[item] * eta[person, fac[item]], sqrt(psi[item]), observed = TRUE)
})

# Two-dimensional 2PL with a fixed factor correlation (ECM integrates on a product grid)
model_mirt_q <- jaba.graph::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ multi_normal(zero, cov = R, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person, fac[item]] - b[item], observed = TRUE)
})

# Wishart for the precision matrix, logit responses
model_wish <- jaba.graph::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  P ~ wishart(nu = 4, Sigma = I2)
  theta ~ multi_normal(zero, prec = P, dim = N)
  y ~ bernoulli(logit = theta[person, fac[item]] - b[item], observed = TRUE)
})

# CFA with integration: the loading of the first item of each factor is fixed at 1 (mk), Phi is estimated by ECM
model_cfa_q <- jaba.graph::jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N) |> quadrature()
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) * eta[person, fac[item]], sqrt(psi[item]),
    observed = TRUE)
})

# ---- Growth curves and SEM ---------------------------------------------------------------

# Linear growth: person intercept and slope ~ MVN((2, 0.5), Phi), four time points
sim_growth <- function(N = 200, Tn = 4, seed = 1) {
  set.seed(seed)
  time <- seq_len(Tn) - 1
  B <- cbind(stats::rnorm(N, 2, 1), stats::rnorm(N, 0.5, 0.3))
  B[, 2] <- B[, 2] + 0.1 * (B[, 1] - 2)
  person <- rep(seq_len(N), Tn)
  occ <- rep(seq_len(Tn), each = N)
  list(y = B[person, 1] + B[person, 2] * time[occ] + stats::rnorm(N * Tn, 0, 0.5),
    person = person, occ = occ, time = time, N = N, T = Tn, I2 = diag(2))
}

model_growth <- jaba.graph::jaba_model({
  mu ~ normal(0, 10, dim = 2)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  psi ~ inv_gamma(2, 1)
  b ~ multi_normal(mu, cov = Phi, dim = N)
  y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi), observed = TRUE)
})

model_growth_q <- jaba.graph::jaba_model({
  mu ~ normal(0, 10, dim = 2)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  psi ~ inv_gamma(2, 1)
  b ~ multi_normal(mu, cov = Phi, dim = N) |> quadrature()
  y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi), observed = TRUE)
})

# Latent regression eta2 = beta eta1 + zeta, three items each, the loading of the first item of each factor fixed at 1
sim_sem <- function(N = 300, seed = 2) {
  set.seed(seed)
  e1 <- stats::rnorm(N)
  e2 <- 0.6 * e1 + stats::rnorm(N, 0, 0.8)
  J <- 6
  fac <- rep(1:2, each = 3)
  lam <- c(1, 0.8, 1.2, 1, 0.9, 1.1)
  item <- rep(seq_len(J), each = N)
  person <- rep(seq_len(N), J)
  eta <- ifelse(fac[item] == 1, e1[person], e2[person])
  list(y = lam[item] * eta + stats::rnorm(N * J, 0, 0.6), person = person, item = item, N = N, J = J,
    f1 = as.numeric(fac == 1), mk = c(1, 0, 0, 1, 0, 0))
}

model_sem <- jaba.graph::jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  beta ~ normal(0, 2)
  v1 ~ inv_gamma(2, 1)
  v2 ~ inv_gamma(2, 1)
  eta1 ~ normal(0, sqrt(v1), dim = N)
  eta2 ~ normal(beta * eta1, sqrt(v2), dim = N)
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) *
    (f1[item] * eta1[person] + (1 - f1[item]) * eta2[person]), sqrt(psi[item]), observed = TRUE)
})

# SEM with joint integration: eta1 and eta2 are integrated together (one two-dimensional grid per person)
model_sem_q <- jaba.graph::jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  beta ~ normal(0, 2)
  v1 ~ inv_gamma(2, 1)
  v2 ~ inv_gamma(2, 1)
  eta1 ~ normal(0, sqrt(v1), dim = N) |> quadrature()
  eta2 ~ normal(beta * eta1, sqrt(v2), dim = N) |> quadrature()
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) *
    (f1[item] * eta1[person] + (1 - f1[item]) * eta2[person]), sqrt(psi[item]), observed = TRUE)
})

# ---- Cognitive diagnosis: DINA (written as in golden g347) --------------------------------

sim_dina <- function(N = 200, K = 2, seed = 1) {
  set.seed(seed)
  Q <- rbind(diag(K), diag(K), c(1, 1), c(1, 1), c(1, 0), c(0, 1))
  J <- nrow(Q)
  A <- matrix(rbinom(N * K, 1, 0.5), N)
  eta <- (A %*% t(Q)) == matrix(rowSums(Q), N, J, byrow = TRUE)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  p <- ifelse(eta[cbind(person, item)], 0.85, 0.2)
  list(y = rbinom(N * J, 1, p), person = person, item = item, Q = Q, n = N, n_item = J, K = K)
}

model_dina <- jaba.graph::jaba_model({
  pk ~ beta(1, 1, dim = K)
  alpha ~ enumerate(bernoulli(p = pk, dim = c(n, K)))
  guess ~ normal(0, 3, dim = n_item)
  one_minus_slip ~ normal(0, 3, dim = n_item)
  mastery <- prod(alpha[person, ]^Q[item, ])
  y ~ bernoulli(p = mastery * plogis(one_minus_slip[item]) + (1 - mastery) * plogis(guess[item]), observed = TRUE)
})

dina_init <- function(cm) {
  init <- cm$values
  init$guess[] <- -1.5
  init$one_minus_slip[] <- 1.5
  init
}

# G-DINA (logit link, K = 2): main effects and interaction are both affine in the logit
sim_gdina <- function(N = 500, seed = 7) {
  set.seed(seed)
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1), c(1, 1), c(1, 0), c(0, 1), c(1, 1), c(1, 0))
  J <- nrow(Q)
  A <- matrix(rbinom(N * 2, 1, 0.5), N)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  lg <- -1.2 + A[person, 1] * Q[item, 1] + A[person, 2] * Q[item, 2] + 1.2 * A[person, 1] * A[person, 2] * Q[item, 1] * Q[item, 2]
  list(y = rbinom(N * J, 1, plogis(lg)), person = person, item = item, Q = Q, n = N, n_item = J, K = 2)
}

model_gdina <- jaba.graph::jaba_model({
  pk ~ beta(1, 1, dim = K)
  alpha ~ enumerate(bernoulli(p = pk, dim = c(n, K)))
  b0 ~ normal(0, 3, dim = n_item)
  b1 ~ normal(0, 3, dim = n_item)
  b2 ~ normal(0, 3, dim = n_item)
  b12 ~ normal(0, 3, dim = n_item)
  y ~ bernoulli(logit = b0[item] + b1[item] * Q[item, 1] * alpha[person, 1] + b2[item] * Q[item, 2] * alpha[person, 2] +
    b12[item] * Q[item, 1] * Q[item, 2] * alpha[person, 1] * alpha[person, 2], observed = TRUE)
})

# Higher-order DINA: the prior of the attributes is logit = lam_k theta_i - bk_k, with theta integrated out
sim_hodina <- function(N = 600, seed = 11) {
  set.seed(seed)
  K <- 3
  Q <- rbind(diag(K), diag(K), c(1, 1, 0), c(0, 1, 1), c(1, 0, 1), c(1, 1, 1), c(1, 0, 0), c(0, 1, 0))
  J <- nrow(Q)
  th <- rnorm(N)
  A <- matrix(rbinom(N * K, 1, plogis(outer(th, c(1.5, 1.2, 1.8)) - matrix(c(-0.5, 0, 0.5), N, K, byrow = TRUE))), N)
  eta <- (A %*% t(Q)) == matrix(rowSums(Q), N, J, byrow = TRUE)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  list(y = rbinom(N * J, 1, ifelse(eta[cbind(person, item)], 0.85, 0.2)), person = person, item = item, Q = Q,
    n = N, n_item = J, K = K)
}

model_hodina <- jaba.graph::jaba_model({
  theta ~ normal(0, 1, dim = n) |> quadrature()
  lam ~ normal(0, 3, dim = K)
  bk ~ normal(0, 3, dim = K)
  alpha ~ enumerate(bernoulli(logit = lam * theta - bk, dim = c(n, K)))
  guess ~ normal(0, 3, dim = n_item)
  one_minus_slip ~ normal(0, 3, dim = n_item)
  mastery <- prod(alpha[person, ]^Q[item, ])
  y ~ bernoulli(p = mastery * plogis(one_minus_slip[item]) + (1 - mastery) * plogis(guess[item]), observed = TRUE)
})

# ---- Polytomous items: PCM, GPCM, TPPCM, GRM, NRM ------------------------------------
# type: pcm (common slope), gpcm (one slope per item), tppcm (one slope per step), grm (cumulative logit)
sim_poly <- function(N = 500, J = 5, K = 4, type = "pcm", seed = 21) {
  set.seed(seed)
  L <- K - 1
  th <- stats::rnorm(N)
  # The steps are spread out so that every category occurs (with an empty category the ML is on the boundary, and external
  # packages recode the categories)
  steps <- t(apply(matrix(stats::rnorm(J * L, 0, 0.5), J), 1, sort)) + matrix(seq(-1.2, 1.2, length.out = L), J, L, byrow = TRUE)
  disc <- switch(type,
    pcm = matrix(1.2, J, L),
    gpcm = matrix(stats::runif(J, 0.7, 1.8), J, L),
    tppcm = matrix(stats::runif(J * L, 0.5, 2), J),
    grm = matrix(stats::runif(J, 0.7, 1.8), J, L)
  )
  person <- rep(seq_len(N), times = J)
  item <- rep(seq_len(J), each = N)
  y <- integer(N * J)
  for (r in seq_along(y)) {
    j <- item[r]
    e <- th[person[r]]
    if (type == "grm") {
      p_le <- c(stats::plogis(disc[j, 1] * (steps[j, ] - e)), 1)
      y[r] <- 1L + sum(stats::runif(1) > p_le)
    } else {
      lp <- cumsum(c(0, disc[j, ] * (e - steps[j, ])))
      y[r] <- sample.int(K, 1, prob = exp(lp - max(lp)))
    }
  }
  list(y = y, person = person, item = item, N = N, J = J, K = K, L = L, wide = matrix(y, N, J) - 1L,
    zero = matrix(c(0, rep(NA, L)), J, K, byrow = TRUE))
}

model_pcm <- jaba.graph::jaba_model({
  s ~ normal(1, 1, lower = 0)
  d ~ normal(0, 2, dim = c(J, L))
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = s, observed = TRUE)
})

model_gpcm <- jaba.graph::jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  d ~ normal(0, 2, dim = c(J, L))
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = a[item], observed = TRUE)
})

# The step slopes are restricted to be positive (as in birt and sirt::xxirt). Without the lower bound, a slope that passes
# through 0 makes its step diverge
model_tppcm <- jaba.graph::jaba_model({
  a ~ normal(1, 1, dim = c(J, L), lower = 0)
  d ~ normal(0, 2, dim = c(J, L))
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = a[item, ], observed = TRUE)
})

model_grm <- jaba.graph::jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  cc ~ normal(0, 3, dim = c(J, L)) |> ordered(axis = 2)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ ordered_logistic(eta = a[item] * theta[person], cutpoints = cc[item, ], observed = TRUE)
})

# NRM (Bock): log P(y = k) = sl[item, k] theta + ic[item, k] - logsumexp, the first category fixed at 0
model_nrm <- jaba.graph::jaba_model({
  sl ~ normal(0, 2, dim = c(J, K)) |> fix(zero)
  ic ~ normal(0, 3, dim = c(J, K)) |> fix(zero)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ categorical(logit = sl[item, ] * theta[person] + ic[item, ], observed = TRUE)
})

# Comparison of absolute errors (the tolerance of testthat 3e is relative)
expect_close <- function(x, y, tol) expect_lt(max(abs(as.vector(x) - as.vector(y))), tol)
