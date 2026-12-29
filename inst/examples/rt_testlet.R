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
print(cond_equations(testlet_model))

set.seed(8)
N <- getOption("rt.n_person", 1000)
J <- 24
design <- c(unclass(rt_design(N, J)), list(D = 6, testlet_of = rep(1:6, each = 4)))
true <- list(a = runif(J, 0.7, 2), b = rnorm(J), s = sqrt(c(0.2, 0.5, 1, 0.2, 0.5, 1)))
d <- cond_simulate(testlet_model, design, at = true)
truth <- attr(d, "truth")

n_iter <- getOption("rt.n_iter", 3000)
n_burn <- getOption("rt.n_burn", 1000)
with_testlets <- cond_gibbs(cond_model(testlet_model, d), n_iter = n_iter, n_burn = n_burn, monitor = c("a", "b", "s", "theta"))
two_pl <- cond_gibbs(cond_model(rt_model("irt"), d), n_iter = n_iter, n_burn = n_burn, monitor = c("a", "b", "theta"))

cat("\nTestlet variances\n")
s2 <- with_testlets$draws[, sprintf("s[%d]", 1:6)]^2
print(round(rbind(true = true$s^2, estimate = colMeans(s2), sd = apply(s2, 2, sd)), 2))
cat("\nTestlet model\n")
print(cond_recovery(with_testlets, truth, pars = c("a", "b", "theta")))
cat("\n2PL, which leaves the testlets out: look at the coverage of theta\n")
print(cond_recovery(two_pl, truth, pars = c("a", "b", "theta")))
