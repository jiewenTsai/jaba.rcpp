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
d <- c(list(N = N, J = J), expand.grid(person = 1:N, item = 1:J))
theta <- rnorm(N)
zeta <- rnorm(N, true$c * theta, sqrt(true$v))
d$lt <- with(d, rnorm(N * J, true$lambda[item] - zeta[person], true$sigma[item]))
d$y <- with(d, rbinom(N * J, 1, plogis(true$a[item] * (theta[person] - b[item]) + true$phi[item] * (lt - true$lambda[item] + zeta[person]))))

pars <- c("a", "b", "phi", "lambda", "sigma", "c", "v")
f <- fit(jaba_graph(dependence_model, d), gibbs(draws = getOption("rt.n_iter", 3000), warmup = getOption("rt.n_burn", 1000), chains = 1,
  control = list(monitor = pars)))
print(cbind(true = unlist(true[pars]), as.data.frame(summary(f))[c("mean", "sd", "q2.5", "q97.5")]), digits = 2)
draws <- as.matrix(f)
phi <- draws[, startsWith(colnames(draws), "phi[")]
b_hat <- colMeans(draws[, startsWith(colnames(draws), "b[")])
cat("\nphi against the difficulty; the slope is 0.5 in the simulation\n")
print(round(cbind(b, phi = 0.5 * b, estimate = colMeans(phi), lower = apply(phi, 2, quantile, 0.025), upper = apply(phi, 2, quantile, 0.975)), 2))
print(round(coef(lm(colMeans(phi) ~ b_hat)), 2))
