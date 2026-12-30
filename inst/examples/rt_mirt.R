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
theta1 <- rnorm(N)
theta2 <- rnorm(N, true$r * theta1, sqrt(1 - true$r^2))
zeta <- rnorm(N, true$c1 * theta1 + true$c2 * theta2, sqrt(true$v))
d <- c(list(N = N, J = J, Q1 = Q1, Q2 = Q2, I2 = diag(2)), expand.grid(person = 1:N, item = 1:J))
d$y <- with(d, rbinom(N * J, 1, plogis((Q1 * true$a1)[item] * theta1[person] + (Q2 * true$a2)[item] * theta2[person] + true$xi[item, 1])))
d$lt <- with(d, rnorm(N * J, true$xi[item, 2] - zeta[person], true$sigma[item]))

f <- fit(jaba_graph(mirt_rt_model, d), gibbs(draws = getOption("rt.n_iter", 3000), warmup = getOption("rt.n_burn", 1000), chains = 1,
  control = list(monitor = c("a1", "a2", "r", "c1", "c2", "v", "xi", "sigma"))))
draws <- as.matrix(f)
g <- as.data.frame(draws[, c("r", "c1", "c2", "v")])
var_zeta <- g$c1^2 + g$c2^2 + 2 * g$r * g$c1 * g$c2 + g$v
person <- cbind(r = g$r, cor_theta1_zeta = (g$c1 + g$r * g$c2) / sqrt(var_zeta), cor_theta2_zeta = (g$c2 + g$r * g$c1) / sqrt(var_zeta), var_zeta)
cat("Persons\n")
print(round(cbind(true = c(.3, -.3, -.3, .25), sample = c(cor(theta1, theta2), cor(theta1, zeta), cor(theta2, zeta), var(zeta)),
  estimate = colMeans(person), sd = apply(person, 2, sd)), 3))
estimate_of <- function(name) unname(colMeans(draws[, startsWith(colnames(draws), paste0(name, "["))]))
rmse <- function(estimate, true) sqrt(mean((estimate - true)^2))
cat("\nItems: root mean squared error\n")
print(round(c(xi = rmse(estimate_of("xi"), true$xi), sigma = rmse(estimate_of("sigma"), true$sigma)), 3))
loadings <- c(estimate_of("a1")[Q1 == 1], estimate_of("a2")[Q2 == 1])
cat(sprintf("RMSE of the loadings: %.3f\n", rmse(loadings, c(true$a1[Q1 == 1], true$a2[Q2 == 1]))))
