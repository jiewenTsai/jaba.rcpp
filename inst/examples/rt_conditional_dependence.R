# Conditional dependence between response time and accuracy (Bolsinova, De Boeck & Tijmstra, 2017).
#   logit P(y_ij = 1) = a_i (theta_j - b_i) + phi_i r_ij,   r_ij = log t_ij - lambda_i + zeta_j
#   log t_ij ~ N(lambda_i - zeta_j, sigma_i^2),  theta_j ~ N(0, 1),  zeta_j ~ N(c theta_j, v)
# r > 0: slower than expected for this person and this item. phi > 0: slow responses are more often
# correct. This is the intercept part of their model, with the residual not standardized.
library(jaba.graph)
library(jaba.rcpp)

dependence_model <- jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 3, dim = J)
  phi ~ normal(0, 1, dim = J)
  lambda ~ normal(0, 10, dim = J)
  sigma ~ half_t(3, 1, dim = J)
  c ~ normal(0, 1)
  v ~ half_t_var(3, 1)
  theta ~ normal(0, 1, dim = N)
  zeta ~ normal(c * theta, sqrt(v), dim = N)
  lt ~ normal(lambda[item] - zeta[person], sigma[item], observed = TRUE)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]) + phi[item] * (lt - lambda[item] + zeta[person]), observed = TRUE)
})

# phi grows with the difficulty: slow responses help on hard items and hurt on easy ones
set.seed(10)
N <- getOption("rt.n_person", 1000)
J <- 12
b <- seq(-1.5, 1.5, length.out = J)
true <- list(a = runif(J, 0.8, 1.8), b = b, phi = 0.5 * b, lambda = rnorm(J, 4, 0.3), sigma = runif(J, 0.4, 0.6), c = -0.4, v = 0.25)
d <- cond_simulate(dependence_model, rt_design(N, J), at = true)

fit <- cond_gibbs(cond_model(dependence_model, d), n_iter = getOption("rt.n_iter", 3000), n_burn = getOption("rt.n_burn", 1000),
  monitor = c("a", "b", "phi", "lambda", "sigma", "c", "v"))
print(cond_recovery(fit, attr(d, "truth"), pars = c("a", "b", "phi", "lambda", "sigma", "c", "v")))
phi <- fit$draws[, startsWith(colnames(fit$draws), "phi[")]
b_hat <- colMeans(fit$draws[, startsWith(colnames(fit$draws), "b[")])
cat("\nphi against the difficulty; the slope is 0.5 in the simulation\n")
print(round(cbind(b, phi = 0.5 * b, estimate = colMeans(phi), lower = apply(phi, 2, quantile, 0.025), upper = apply(phi, 2, quantile, 0.975)), 2))
print(round(coef(lm(colMeans(phi) ~ b_hat)), 2))
