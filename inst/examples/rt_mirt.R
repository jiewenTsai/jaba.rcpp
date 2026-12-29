# Two abilities with response times (Man, Harring, Jiao & Zhan, 2019).
#   logit P(y_ij = 1) = a1_i theta1_j + a2_i theta2_j + d_i       a loading is 0 where the item does not load
#   log t_ij ~ N(lambda_i - zeta_j, sigma_i^2)
#   cor(theta1, theta2) = r,  zeta_j ~ N(c1 theta1_j + c2 theta2_j, v),  (d_i, lambda_i) ~ N(mu, SI)
library(jaba.graph)
library(jaba.rcpp)

mirt_rt_model <- jaba_model({
  a1 ~ normal(1, 1, dim = J, lower = 0)
  a2 ~ normal(1, 1, dim = J, lower = 0)
  r ~ uniform(-1, 1)
  c1 ~ normal(0, 1)
  c2 ~ normal(0, 1)
  v ~ half_t_var(3, 1)
  sigma ~ half_t(3, 1, dim = J)
  mu ~ normal(0, 10, dim = 2)
  SI ~ inv_wishart(nu = 4, Sigma = I2)
  xi ~ multi_normal(mu, cov = SI, dim = J)       # d, lambda of an item
  theta1 ~ normal(0, 1, dim = N)
  theta2 ~ normal(r * theta1, sqrt(1 - r^2), dim = N)
  zeta ~ normal(c1 * theta1 + c2 * theta2, sqrt(v), dim = N)
  y ~ bernoulli(logit = Q1[item] * a1[item] * theta1[person] + Q2[item] * a2[item] * theta2[person] + xi[item, 1], observed = TRUE)
  lt ~ normal(xi[item, 2] - zeta[person], sigma[item], observed = TRUE)
})

# the design of the paper: correlation .3 between the abilities, -.3 between ability and speed,
# SD of speed .5; items 1-2 load on the first ability, 3-4 on the second, the others on both
set.seed(9)
N <- getOption("rt.n_person", 1500)
J <- 15
Q1 <- c(1, 1, 0, 0, rep(1, 11))
Q2 <- c(0, 0, 1, 1, rep(1, 11))
R <- matrix(c(1, .3, .3, 1), 2)
cc <- solve(R, c(-.15, -.15))
SI <- matrix(c(1, .12, .12, .16), 2)
true <- list(a1 = runif(J, 0.7, 1.8), a2 = runif(J, 0.7, 1.8), r = .3, c1 = cc[1], c2 = cc[2], v = .25 - sum(cc * c(-.15, -.15)),
  sigma = 1 / runif(J, 1, 2), mu = c(0, 4), SI = SI, xi = matrix(rnorm(2 * J), J) %*% chol(SI) + rep(c(0, 4), each = J))
d <- cond_simulate(mirt_rt_model, c(unclass(rt_design(N, J)), list(Q1 = Q1, Q2 = Q2, I2 = diag(2))), at = true)
truth <- attr(d, "truth")

fit <- cond_gibbs(cond_model(mirt_rt_model, d), n_iter = getOption("rt.n_iter", 3000), n_burn = getOption("rt.n_burn", 1000),
  monitor = c("a1", "a2", "r", "c1", "c2", "v", "xi", "sigma", "theta1", "theta2"))
g <- as.data.frame(fit$draws[, c("r", "c1", "c2", "v")])
var_zeta <- g$c1^2 + g$c2^2 + 2 * g$r * g$c1 * g$c2 + g$v
person <- cbind(r = g$r, cor_theta1_zeta = (g$c1 + g$r * g$c2) / sqrt(var_zeta), cor_theta2_zeta = (g$c2 + g$r * g$c1) / sqrt(var_zeta), var_zeta)
cat("Persons\n")
print(round(cbind(true = c(.3, -.3, -.3, .25), sample = c(cor(truth$theta1, truth$theta2), cor(truth$theta1, truth$zeta), cor(truth$theta2, truth$zeta), var(truth$zeta)),
  estimate = colMeans(person), sd = apply(person, 2, sd)), 3))
cat("\nItems, and the loadings where the item loads\n")
print(cond_recovery(fit, truth, pars = c("xi", "sigma")))
estimate_of <- function(name) unname(colMeans(fit$draws[, startsWith(colnames(fit$draws), paste0(name, "["))]))
loadings <- c(estimate_of("a1")[Q1 == 1], estimate_of("a2")[Q2 == 1])
cat(sprintf("RMSE of the loadings: %.3f\n", sqrt(mean((loadings - c(true$a1[Q1 == 1], true$a2[Q2 == 1]))^2))))
