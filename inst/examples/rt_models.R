# Five models of responses and response times. Copy one and change it: a prior, a covariate, a distribution.
#
#   irt      responses only
#   null     lognormal times; speed and ability are correlated (van der Linden, 2007)
#   latreg   as null, and ability and speed both depend on a covariate x of the persons
#   latent   speed is regressed on ability and on x
#   cross    speed and ability are independent, and ability enters the time of item i with its own weight rho[i]
#
# In all five the logit of a correct response is a[item] * (theta[person] - b[item]). theta is ability, with
# residual variance 1. zeta is speed, and the log time lt has the mean lambda[item] - zeta[person]. The times
# have their own index columns, person_t and item_t, as in the result of jaba_data(resp, time = ).
#
# Changes that are often needed
#   Rasch / 1PL               leave out the line of a, and write logit = theta[person] - b[item]
#   variance of speed is 1    in null: leave out v, write cc ~ uniform(-1, 1) and zeta ~ normal(cc * theta, sqrt(1 - cc^2), dim = N);
#                             cc is then the correlation
#   few persons               the posterior mode of v can be 0 with half_t_var(). A prior that is 0 at 0 helps:
#                             v ~ inv_gamma(2, 0.1) and sigma2 ~ inv_gamma(2, 0.1, dim = J)
#   times with outliers       lt ~ student_t(5, lambda[item_t] - zeta[person_t], sqrt(sigma2[item_t]), observed = TRUE)
#   a quantile of the times   in cross: sigma ~ half_t_var(3, 1, dim = J) in place of sigma2, and
#                             lt ~ asymmetric_laplace(lambda[item_t] - zeta[person_t] - rho[item_t] * theta[person_t],
#                               sigma[item_t], 0.25, observed = TRUE); use gibbs() for this model
library(jaba.graph)
library(jaba.rcpp)

irt <- jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})

# half_t_var(3, 1): the square root of the variance has a half-t prior with 3 degrees of freedom and scale 1
null <- jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 3, dim = J)
  lambda ~ normal(0, 10, dim = J)
  sigma2 ~ half_t_var(3, 1, dim = J)
  cc ~ normal(0, 1)
  v ~ half_t_var(3, 1)
  theta ~ normal(0, 1, dim = N)
  zeta ~ normal(cc * theta, sqrt(v), dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  lt ~ normal(lambda[item_t] - zeta[person_t], sqrt(sigma2[item_t]), observed = TRUE)
})

latreg <- jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 3, dim = J)
  lambda ~ normal(0, 10, dim = J)
  sigma2 ~ half_t_var(3, 1, dim = J)
  beta_theta ~ normal(0, 1)
  beta_zeta ~ normal(0, 1)
  cc ~ normal(0, 1)
  v ~ half_t_var(3, 1)
  theta ~ normal(beta_theta * x, 1, dim = N)
  zeta ~ normal(beta_zeta * x + cc * (theta - beta_theta * x), sqrt(v), dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  lt ~ normal(lambda[item_t] - zeta[person_t], sqrt(sigma2[item_t]), observed = TRUE)
})

latent <- jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 3, dim = J)
  lambda ~ normal(0, 10, dim = J)
  sigma2 ~ half_t_var(3, 1, dim = J)
  beta_zeta ~ normal(0, 1)
  cc ~ normal(0, 1)
  v ~ half_t_var(3, 1)
  theta ~ normal(0, 1, dim = N)
  zeta ~ normal(beta_zeta * x + cc * theta, sqrt(v), dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  lt ~ normal(lambda[item_t] - zeta[person_t], sqrt(sigma2[item_t]), observed = TRUE)
})

cross <- jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 3, dim = J)
  lambda ~ normal(0, 10, dim = J)
  sigma2 ~ half_t_var(3, 1, dim = J)
  rho ~ normal(0, 1, dim = J)
  v ~ half_t_var(3, 1)
  theta ~ normal(0, 1, dim = N)
  zeta ~ normal(0, sqrt(v), dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  lt ~ normal(lambda[item_t] - zeta[person_t] - rho[item_t] * theta[person_t], sqrt(sigma2[item_t]), observed = TRUE)
})

# 300 persons, 6 items, a covariate; the correlation of ability and speed is about 0.55
set.seed(1)
N <- 300
J <- 6
x <- rnorm(N)
theta <- 0.5 * x + rnorm(N)
zeta <- 0.3 * (theta - 0.5 * x) + rnorm(N, 0, 0.45)
resp <- matrix(rbinom(N * J, 1, plogis(1.2 * outer(theta, c(-1, -0.5, 0, 0, 0.5, 1), "-"))), N)
time <- exp(matrix(rnorm(N * J, 3.5 - zeta, 0.5), N))
d <- c(unclass(jaba_data(resp, time = time)), list(x = x))

g <- jaba_graph(null, d) |> integrate_out(theta, zeta)
f_null <- fit(g, ecm("ml"))
print(as.data.frame(summary(f_null), wide = TRUE), digits = 2)    # one row per item

# does ability have its own effect on the times of some items? For anova() both models are fitted by maximum likelihood
f_cross <- fit(jaba_graph(cross, d) |> integrate_out(theta, zeta), ecm("ml"))
print(AIC(f_null, f_cross))

# the correlation of ability and speed, with its uncertainty
s <- fit(jaba_graph(null, d), gibbs(draws = getOption("rt.n_iter", 1000), warmup = getOption("rt.n_burn", 500), chains = 1))
r <- as.matrix(s)[, "cc"] / sqrt(as.matrix(s)[, "cc"]^2 + as.matrix(s)[, "v"])
print(round(quantile(r, c(0.025, 0.5, 0.975)), 2))
