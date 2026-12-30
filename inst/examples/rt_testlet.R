# The testlet model (Bradlow, Wainer & Wang, 1999; logistic: Wang, Bradlow & Wainer, 2002).
#   logit P(y_ij = 1) = a_i (theta_j - b_i - gamma_jd),  gamma_jd ~ N(0, s_d^2),  item i in testlet d
# The 2PL without gamma ignores the dependence inside a testlet: its posterior SDs of ability are too small.
library(jaba.graph)
library(jaba.rcpp)

testlet_model <- jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 3, dim = J)
  s ~ half_t(3, 1, dim = D)
  theta ~ normal(0, 1, dim = N)
  gamma ~ normal(0, s, dim = c(person = N, testlet = D))
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item] - gamma[person, testlet_of[item]]), observed = TRUE)
})
two_pl_model <- jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})

set.seed(8)
N <- getOption("rt.n_person", 1000)
J <- 24
testlet_of <- rep(1:6, each = 4)
true <- list(a = runif(J, 0.7, 2), b = rnorm(J), s = sqrt(c(0.2, 0.5, 1, 0.2, 0.5, 1)))
theta <- rnorm(N)
gamma <- matrix(rnorm(N * 6), N) %*% diag(true$s)
d <- c(list(N = N, J = J), expand.grid(person = 1:N, item = 1:J))
d$y <- with(d, rbinom(N * J, 1, plogis(true$a[item] * (theta[person] - true$b[item] - gamma[cbind(person, testlet_of[item])]))))

how <- gibbs(draws = getOption("rt.n_iter", 3000), warmup = getOption("rt.n_burn", 1000), chains = 1)
with_testlets <- fit(jaba_graph(testlet_model, c(d, list(D = 6, testlet_of = testlet_of))), how)
two_pl <- fit(jaba_graph(two_pl_model, d), how)

cat("\nTestlet variances\n")
s2 <- as.matrix(with_testlets)[, sprintf("s[%d]", 1:6)]^2
print(round(rbind(true = true$s^2, estimate = colMeans(s2), sd = apply(s2, 2, sd)), 2))

# the share of 95% intervals that hold the true ability
coverage <- function(f) {
  s <- summary(f, pars = "theta")
  mean(s$q2.5 < theta & theta < s$q97.5)
}
cat("\nCoverage of the 95% intervals of theta\n")
print(round(c(testlet = coverage(with_testlets), two_pl = coverage(two_pl)), 3))
