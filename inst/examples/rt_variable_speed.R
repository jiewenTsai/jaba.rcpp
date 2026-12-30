# Speed that changes during the test (Fox & Marianti, 2016; LNIRTQ of the LNIRT package), on the
# Amsterdam Chess Test: 259 players, 40 items.
#   P(y_ij = 1) = Phi(a_i theta_j - b_i)
#   log t_ij ~ N(lambda_i - phi_i (zeta0_j + zeta1_j x_i + zeta2_j x_i^2), sigma2_i),  x_i = (i - 1) / J
#   theta_j ~ N(mu_t + c0 zeta0_j + c1 zeta1_j + c2 zeta2_j, v)
# The three parts of speed are independent.
#
# The scales of ability and speed must be fixed in the model, not afterwards. LNIRTQ sets prod(a) =
# prod(phi) = 1 and mean(b) = 0. Here the item means are held at E(a) = E(phi) = 1 and E(b) = 0 (sd0),
# and the small rest is removed from the draws. With free item means (sd0 = sqrt(v0)) the priors of the
# variances pull the scale away (a is then about 0.2 on average), and the correlation of ability and
# speed at the start of the test becomes .80 instead of .76.
library(jaba.graph)
library(jaba.rcpp)

speed_model <- jaba_model({
  mu ~ normal(mu0, sd0, dim = 4)
  SI ~ inv_wishart(nu = 4, Sigma = V0)
  xi ~ multi_normal(mu, cov = SI, dim = J)        # a, b, phi, lambda of an item
  sigma2 ~ inv_gamma(0.001, 5, dim = J)
  s0 ~ inv_gamma(0.001, 0.5)
  s1 ~ inv_gamma(0.001, 0.5)
  s2 ~ inv_gamma(0.001, 0.5)
  c0 ~ normal(0, 100)
  c1 ~ normal(0, 100)
  c2 ~ normal(0, 100)
  mu_t ~ normal(0, 0.316)
  v ~ inv_gamma(0.001, 5)
  zeta0 ~ normal(0, sqrt(s0), dim = N)
  zeta1 ~ normal(0, sqrt(s1), dim = N)
  zeta2 ~ normal(0, sqrt(s2), dim = N)
  theta ~ normal(mu_t + c0 * zeta0 + c1 * zeta1 + c2 * zeta2, sqrt(v), dim = N)
  y ~ bernoulli(probit = xi[item, 1] * theta[person] - xi[item, 2], observed = TRUE)
  lt ~ normal(xi[item_t, 4] - xi[item_t, 3] * (zeta0[person_t] + x[item_t] * zeta1[person_t] + x2[item_t] * zeta2[person_t]),
    sqrt(sigma2[item_t]), observed = TRUE)
})
v0 <- c(0.05, 0.3, 0.05, 0.3)

# person covariances on the scale prod(a) = prod(phi) = 1
speed_table <- function(fit, J) {
  g <- fit$draws
  xi <- array(g[, startsWith(colnames(g), "xi[")], c(nrow(g), J, 4))
  ga <- exp(rowMeans(log(abs(xi[, , 1]))))
  gp <- exp(rowMeans(log(abs(xi[, , 3]))))
  s <- g[, c("s0", "s1", "s2")] * gp^2
  cc <- g[, c("c0", "c1", "c2")] * ga / gp
  var_theta <- g[, "v"] * ga^2 + rowSums(cc^2 * s)
  out <- cbind(var_theta, s, cc * s, cc * s / sqrt(var_theta * s))
  colnames(out) <- c("var_theta", paste0("var_zeta", 0:2), paste0("cov", 0:2), paste0("cor", 0:2))
  out
}

if (!requireNamespace("LNIRT", quietly = TRUE)) stop("this example uses the data of the LNIRT package")
data("AmsterdamChess", package = "LNIRT")
resp <- as.matrix(AmsterdamChess[paste0("Y", 1:40)])
resp[resp == 9] <- NA                                      # 9: no response
time <- as.matrix(AmsterdamChess[paste0("RT", 1:40)])
time[time == 10000] <- NA                                  # 10000: no time
d <- jaba_data(resp, time = time)
x <- (seq_len(d$J) - 1) / d$J

set.seed(1)
g <- jaba_graph(speed_model, c(unclass(d), list(x = x, x2 = x^2, mu0 = c(1, 0, 1, 0), sd0 = c(0.01, 0.01, 0.01, sqrt(0.3)), V0 = diag(v0))))
f <- fit(g, gibbs(draws = getOption("rt.n_iter", 10000), warmup = getOption("rt.n_burn", 1000), chains = 1,
  control = list(monitor = c("xi", "s0", "s1", "s2", "c0", "c1", "c2", "v"))))
draws <- speed_table(f, d$J)
published <- c(var_theta = .423, var_zeta0 = .061, var_zeta1 = .112, var_zeta2 = .062, cov0 = .115, cov1 = -.004, cov2 = -.014,
  cor0 = .716, cor1 = -.018, cor2 = -.086)
print(round(cbind(LNIRTQ = published, jaba = colMeans(draws), sd = apply(draws, 2, sd)), 3))
interval <- quantile(draws[, "cor0"], c(0.025, 0.975))
cat(sprintf("cor(ability, speed at the start): %.2f [%.3f, %.3f] (published: .72 [.637, .785])\n", mean(draws[, "cor0"]), interval[1], interval[2]))
