# The joint model of LNIRT (van der Linden, 2007; Klein Entink, Fox & van der Linden, 2009),
# compared with Fox & Marianti (2017, Table 2) on the credential data of the LNIRT package.
#   P(y_ij = 1) = Phi(a_i theta_j - b_i)
#   log t_ij ~ N(lambda_i - phi_i zeta_j, sigma2_i)                  phi_i: time discrimination
#   (theta_j, zeta_j) ~ N(0, SP),  (a_i, b_i, phi_i, lambda_i) ~ N(mu, SI)
# The scales of ability and speed must be fixed in the model, because the priors depend on them. LNIRT
# sets prod(a) = prod(phi) = 1. Here the item means are held at E(a) = E(phi) = 1 (sd0), and the small
# rest is removed from the draws.
library(jaba.graph)
library(jaba.rcpp)

lnirt_model <- jaba_model({
  mu ~ normal(mu0, sd0, dim = 4)
  SI ~ inv_wishart(nu = 4, Sigma = V0)
  xi ~ multi_normal(mu, cov = SI, dim = J)        # a, b, phi, lambda of an item
  sigma2 ~ inv_gamma(0.001, 5, dim = J)
  SP ~ inv_wishart(nu = 2, Sigma = I2)
  eta ~ multi_normal(zero, cov = SP, dim = N)     # ability, speed of a person
  y ~ bernoulli(probit = xi[item, 1] * eta[person, 1] - xi[item, 2], observed = TRUE)
  lt ~ normal(xi[item_t, 4] - xi[item_t, 3] * eta[person_t, 2], sqrt(sigma2[item_t]), observed = TRUE)
})
v0 <- c(0.05, 0.3, 0.05, 0.3)
lnirt_priors <- list(mu0 = c(1, 0, 1, 0), sd0 = c(0.01, sqrt(0.3), 0.01, sqrt(0.3)), V0 = diag(v0), I2 = diag(2), zero = c(0, 0))

# the draws of one matrix variable as an array: draws x rows x columns
draws_of <- function(fit, name, n_col) {
  d <- fit$draws[, startsWith(colnames(fit$draws), paste0(name, "[")), drop = FALSE]
  array(d, c(nrow(d), ncol(d) / n_col, n_col))
}

# person and item covariances on the scale prod(a) = prod(phi) = 1
lnirt_table <- function(fit) {
  xi <- draws_of(fit, "xi", 4)
  SP <- draws_of(fit, "SP", 2)
  SI <- draws_of(fit, "SI", 4)
  ga <- exp(rowMeans(log(abs(xi[, , 1]))))
  gp <- exp(rowMeans(log(abs(xi[, , 3]))))
  cr <- function(k, l) SI[, k, l] / sqrt(SI[, k, k] * SI[, l, l])
  cbind(
    var_theta = SP[, 1, 1] * ga^2, cov = SP[, 1, 2] * ga * gp, var_zeta = SP[, 2, 2] * gp^2,
    SI_a = SI[, 1, 1] / ga^2, SI_b = SI[, 2, 2], SI_phi = SI[, 3, 3] / gp^2, SI_lambda = SI[, 4, 4],
    cor_a_b = cr(1, 2), cor_a_phi = cr(1, 3), cor_a_lambda = cr(1, 4), cor_b_phi = cr(2, 3), cor_b_lambda = cr(2, 4), cor_phi_lambda = cr(3, 4),
    rho = SP[, 1, 2] / sqrt(SP[, 1, 1] * SP[, 2, 2])
  )
}

# person fit of the times (Marianti et al., 2014): the posterior mean of
# sum_i (log t_ij - lambda_i + phi_i zeta_j)^2 / sigma2_i
rt_person_fit <- function(fit, d) {
  xi <- draws_of(fit, "xi", 4)
  eta <- draws_of(fit, "eta", 2)
  s2 <- draws_of(fit, "sigma2", 1)
  i <- as.integer(d$item_t)
  j <- as.integer(d$person_t)
  total <- numeric(d$N)
  use <- round(seq(1, dim(xi)[1], length.out = min(500, dim(xi)[1])))
  for (s in use) {
    r2 <- (d$lt - xi[s, i, 4] + xi[s, i, 3] * eta[s, j, 2])^2 / s2[s, i, 1]
    total <- total + rowsum(r2, j)[, 1]
  }
  data.frame(l_t = total / length(use), n_times = tabulate(j, d$N))
}

if (!requireNamespace("LNIRT", quietly = TRUE)) stop("this example uses the data of the LNIRT package")
data("CredentialForm1", package = "LNIRT")
form <- CredentialForm1[CredentialForm1$Pretest == 6, ]    # 723 test takers
time <- as.matrix(form[paste0("idur.", 1:170)])
time[time == 0] <- NA                                      # a time of 0 is a missing time
d <- cond_data(as.matrix(form[paste0("iraw.", 1:170)]), time = time)

published <- c(
  var_theta = .093, cov = .022, var_zeta = .022, SI_a = .287, SI_b = .24, SI_phi = .115, SI_lambda = .103,
  cor_a_b = -.236, cor_a_phi = .501, cor_a_lambda = .076, cor_b_phi = -.421, cor_b_lambda = .464, cor_phi_lambda = -.322, rho = .486
)
set.seed(1)
fit <- cond_gibbs(cond_model(lnirt_model, c(unclass(d), lnirt_priors)), n_iter = getOption("rt.n_iter", 5000), n_burn = getOption("rt.n_burn", 1000),
  monitor = c("xi", "sigma2", "SP", "SI", "eta"))
draws <- lnirt_table(fit)
print(round(cbind(published, jaba = colMeans(draws), sd = apply(draws, 2, sd)), 3))

pf <- rt_person_fit(fit, d)
flagged <- pf$l_t > qchisq(0.95, pf$n_times)
cat(sprintf("times that do not fit: %d of %d test takers, %.1f%% (published: 124, 17.15%%)\n", sum(flagged), d$N, 100 * mean(flagged)))
